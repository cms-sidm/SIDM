"""Generator-level inputs of two 2024-vs-2018 validation figures, read once into one small npz:

- the generated primary vertex (GenVtx_x, _y, _z) of every event (fig1_beamspot_2024_vs_2018.py);
- per dark photon, the pT of its two leptons and their separation dR, for all events and for the events
  that pass the 2018 generator filter (fig2_kinematics_2024_vs_2018.py).

Samples: m(Zd) = 1.2 GeV, m(bound state) = 200, 500, 800 GeV, at the lifetime whose mean transverse decay
length in the lab is 30 cm (ctau 4.8, 1.9, 1.2 mm), both channels.
- 2024: every SIDMNano ntuple (the `_SIDMNANO.root` file of each job, made from MiniAOD; the files the
  analysis reads) of the 2024 production in /store/user/murtazas/SIDM/run3_signal_miniaod/2024/.
- 2018: every file of the same points in the 2018 v10 signal (LLPNanoAOD, location YAMLs
  sidm/configs/ntuples/signal_{4mu,2mu2e}_v10.yaml), whose production applied the filter at generation.

The 2018 generator filter, as stored in the GEN process PSet of the v10 files:
    (abs(pdgId)==11 || abs(pdgId)==13) && abs(eta)<2.4 && (vertex.rho<740. && abs(vertex.Z)<960.)
    && pt>4. && isLastCopy() && isPromptFinalState() && fromHardProcessFinalState(), at least 4 such leptons.
Emulated on the nano GenPart table with status 1 and the statusFlags bits isPrompt (0), fromHardProcess (8)
and isLastCopy (13); the vertex is the stored (smeared) one. It is applied to the events of both years,
so on 2018 it measures the emulation (every 2018 event passed the real filter).

The leptons of the kinematics are the two direct daughters of each dark photon (pdgId 32), i.e. before
final-state radiation, as in run3_signal_validation.analyze().

Statistical uncertainties: every event fills two dark photons and four leptons, whose values are correlated
(the two dark photons of an event have nearly equal pT), so the bins of a histogram, and the pT and dR
histograms of the same events, are correlated. The filter-passing pT and dR histograms are therefore also
stored as NBOOT event-level bootstrap replicas (each event
weighted by an independent Poisson(1) draw, seeded per file from its URL), at the binning the figure draws
(every 10th storage edge).

Usage (LPC, notebook venv, VOMS proxy for xrootd):
    python -I gen_read_2024_vs_2018.py <out.npz> [n_workers]
"""
import concurrent.futures as cf
import os
import sys
import zlib

import awkward as ak
import fsspec
import numpy as np
import uproot
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
NTUPLE_CFG = os.path.join(HERE, "..", "..", "configs", "ntuples")
EOS = "root://cmseos.fnal.gov/"
DIR_2024 = "/store/user/murtazas/SIDM/run3_signal_miniaod/2024"
CHANNELS = {"4Mu": ("BsTo2DpTo4Mu", "signal_4mu_v10.yaml"), "2Mu2E": ("BsTo2DpTo2Mu2E", "signal_2mu2e_v10.yaml")}
POINTS = [(200, "4p8"), (500, "1p9"), (800, "1p2")]          # (m(bound state) GeV, ctau mm): 30 cm in the lab

# storage binning (fine; the figure builders rebin)
EDGES = dict(vtxx=np.linspace(0.0, 0.04, 401), vtxy=np.linspace(-0.025, 0.055, 801),
             vtxz=np.linspace(-20.0, 20.0, 161), pt=np.linspace(0.0, 500.0, 501),
             dr=np.geomspace(1e-3, 2.0, 331))                       # 100 bins per decade
NBOOT = 100
BOOT_EDGES = {q: EDGES[q][::10] for q in ("pt", "dr")}            # the binning fig2 draws
BRANCHES = ["GenVtx_x", "GenVtx_y", "GenVtx_z", "GenPart_pdgId", "GenPart_status", "GenPart_statusFlags",
            "GenPart_pt", "GenPart_eta", "GenPart_phi", "GenPart_vx", "GenPart_vy", "GenPart_vz",
            "GenPart_genPartIdxMother"]


def filter_2018(a):
    """Per event: the emulated 2018 generator filter (numpy bool)."""
    pid, fl = abs(a["GenPart_pdgId"]), a["GenPart_statusFlags"]
    lep = (((pid == 11) | (pid == 13)) & (a["GenPart_status"] == 1) & ((fl & 1) > 0)
           & ((fl & (1 << 8)) > 0) & ((fl & (1 << 13)) > 0))
    sel = lep & (a["GenPart_pt"] > 4.0) & (abs(a["GenPart_eta"]) < 2.4) \
        & (np.hypot(a["GenPart_vx"], a["GenPart_vy"]) < 740.0) & (abs(a["GenPart_vz"]) < 960.0)
    return ak.to_numpy(ak.sum(sel, axis=1) >= 4)


def read_file(url):
    """Histograms of one file: vertex x/y/z (all events), lepton pT and pair dR (all, filter-passing)."""
    for attempt in range(2):
        try:
            a = uproot.open(url, timeout=120)["Events"].arrays(BRANCHES)
            break
        except OSError:
            if attempt:
                raise
    out = {"n": len(a), "n_pass": 0}
    passes = filter_2018(a)
    out["n_pass"] = int(passes.sum())
    for k in "xyz":
        v = ak.to_numpy(a[f"GenVtx_{k}"])
        out[f"vtx{k}"] = np.histogram(v, EDGES[f"vtx{k}"])[0]
        out[f"vtx{k}_sum"], out[f"vtx{k}_sum2"] = float(v.sum()), float((v.astype(np.float64) ** 2).sum())
    pid, mom = a["GenPart_pdgId"], a["GenPart_genPartIdxMother"]
    mom_pid = pid[ak.where(mom >= 0, mom, 0)]
    dau = ((abs(pid) == 11) | (abs(pid) == 13)) & (mom >= 0) & (abs(mom_pid) == 32)
    idx = ak.local_index(pid)[dau]
    pairs = ak.combinations(idx, 2, fields=["i", "j"])
    pairs = pairs[mom[pairs.i] == mom[pairs.j]]                     # the two daughters of one dark photon
    eta, phi = a["GenPart_eta"], a["GenPart_phi"]
    dphi = np.arctan2(np.sin(phi[pairs.i] - phi[pairs.j]), np.cos(phi[pairs.i] - phi[pairs.j]))
    dr = np.hypot(eta[pairs.i] - eta[pairs.j], dphi)
    pt_all = a["GenPart_pt"][idx]
    pass_dr = ak.broadcast_arrays(passes, dr)[0]
    pass_pt = ak.broadcast_arrays(passes, pt_all)[0]
    dr_f, pt_f = ak.to_numpy(ak.flatten(dr)), ak.to_numpy(ak.flatten(pt_all))
    pdr, ppt = ak.to_numpy(ak.flatten(pass_dr)), ak.to_numpy(ak.flatten(pass_pt))
    out["dr_all"] = np.histogram(dr_f, EDGES["dr"])[0]
    out["dr_pass"] = np.histogram(dr_f[pdr], EDGES["dr"])[0]
    out["pt_all"] = np.histogram(pt_f, EDGES["pt"])[0]
    out["pt_pass"] = np.histogram(pt_f[ppt], EDGES["pt"])[0]
    out["n_dp"] = int(ak.sum(ak.num(dr)))
    # event-level bootstrap of the filter-passing histograms
    w = np.random.default_rng(zlib.crc32(url.encode())).poisson(1.0, size=(NBOOT, len(a)))
    evn = ak.Array(np.arange(len(a)))
    for q, vals, sel, jag in (("dr", dr_f, pdr, dr), ("pt", pt_f, ppt, pt_all)):
        ev = ak.to_numpy(ak.flatten(ak.broadcast_arrays(evn, jag)[0]))[sel]
        out[f"{q}_pass_boot"] = boot_hist(vals[sel], ev, w, BOOT_EDGES[q])
    return out


def boot_hist(vals, ev, w, edges):
    """(NBOOT, n_bins) histograms of vals, entry i weighted by w[:, ev[i]] (the weight of its event)."""
    nb = len(edges) - 1
    b = np.searchsorted(edges, vals, side="right") - 1
    b[vals == edges[-1]] = nb - 1                                   # last bin closed, as np.histogram
    ok = (b >= 0) & (b < nb)
    b, ev = b[ok], ev[ok]
    flat = (np.arange(w.shape[0])[:, None] * nb + b[None, :]).ravel()
    return np.bincount(flat, weights=w[:, ev].ravel(), minlength=w.shape[0] * nb).reshape(w.shape[0], nb)


def files_2024(chan, mbs, ctau):
    sample = f"SIDM_{CHANNELS[chan][0]}_MBs-{mbs}_MDp-1p2_ctau-{ctau}"
    names = fsspec.filesystem("root", hostid="cmseos.fnal.gov").ls(f"{DIR_2024}/{sample}", detail=False)
    urls = sorted(f"{EOS}{DIR_2024}/{sample}/{os.path.basename(p)}" for p in names if p.endswith("_SIDMNANO.root"))
    if not urls:
        raise RuntimeError(f"no SIDMNano files for {sample}")
    return urls


def files_2018(chan, mbs, ctau):
    blk = yaml.safe_load(open(os.path.join(NTUPLE_CFG, CHANNELS[chan][1])))["llpNanoAOD_v2"]
    entry = blk["samples"][f"{chan}_{mbs}GeV_1p2GeV_{ctau}mm"]
    urls = [blk["path"] + entry.get("path", "") + f for f in entry["files"]]
    return [u.replace("root://xcache//", "root://cmseos.fnal.gov//") for u in urls]


def main():
    out_npz = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    jobs = []
    for era, lister in (("2024", files_2024), ("2018", files_2018)):
        for chan in CHANNELS:
            for mbs, ctau in POINTS:
                for url in lister(chan, mbs, ctau):
                    jobs.append((f"{era}_{chan}_{mbs}", url))
    print(f"{len(jobs)} files", flush=True)
    store = {f"{k}_edges": v for k, v in EDGES.items()}
    acc, nfiles, failed = {}, {}, []
    with cf.ProcessPoolExecutor(workers) as ex:
        futs = {ex.submit(read_file, url): (key, url) for key, url in jobs}
        for i, fut in enumerate(cf.as_completed(futs)):
            key, url = futs[fut]
            try:
                r = fut.result()
            except Exception as err:  # pylint: disable=broad-except
                failed.append(url)
                print("FAILED", url, err, flush=True)
                continue
            nfiles[key] = nfiles.get(key, 0) + 1
            for k, v in r.items():
                acc[(key, k)] = acc.get((key, k), 0) + v
            if i % 100 == 0:
                print(f"{i}/{len(jobs)}", flush=True)
    if failed:
        raise SystemExit(f"{len(failed)} files failed; nothing written")
    for (key, k), v in acc.items():
        store[f"{key}_{k}"] = np.asarray(v).astype(np.int64) if k.endswith("_boot") else np.asarray(v)
    for key, n in nfiles.items():
        store[f"{key}_nfiles"] = np.asarray(n)
    np.savez_compressed(out_npz, **store)
    print("wrote", out_npz)
    for key in sorted(nfiles):
        print(f"{key}: {nfiles[key]} files, {int(store[key + '_n'])} events, filter pass "
              f"{int(store[key + '_n_pass'])} ({store[key + '_n_pass'] / store[key + '_n']:.4f}), "
              f"{int(store[key + '_n_dp'])} dark photons with two leptons")


if __name__ == "__main__":
    main()
