"""Generator-filter check, from GenPart with uproot (independent of the processor).

Per event: the status-1 electrons and muons whose ancestor, walking up through mothers of the
same flavour (|pdgId|), is a dark photon (pdgId 32). Stored per event: how many there are, and
how many of them have |eta| < 2.4 and pT > 3, 4, 5 GeV (pT, eta from GenPart_px/py/pz).

    genfilt_scan.py LOCATION_YAML VERSION SAMPLE NFILES OUT.npz     (NFILES 0: all files)
"""
import sys
import awkward as ak
import numpy as np
import uproot
import yaml

cfg, version, sample, nfiles, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
loc = yaml.safe_load(open(cfg))[version]
s = loc["samples"][sample]
files = [(loc["path"] + s.get("path", "") + f).replace("root://xcache/", "root://cmseos.fnal.gov/")
         for f in s["files"]]
if nfiles:
    files = files[:nfiles]
BR = ["run", "luminosityBlock", "event", "GenPart_pdgId", "GenPart_px", "GenPart_py", "GenPart_pz",
      "GenPart_genPartIdxMother", "GenPart_status"]
THR = (3, 4, 5)


def zd_leptons(ev):
    pid, mo = ev.GenPart_pdgId, ev.GenPart_genPartIdxMother
    apid = abs(pid)
    lep = ((apid == 11) | (apid == 13)) & (ev.GenPart_status == 1)
    flav = apid
    cur = mo                                 # walk up from each particle's mother
    for _ in range(100):
        ok = cur >= 0
        safe = ak.where(ok, cur, 0)
        same = ok & (apid[safe] == flav)
        if not ak.any(same):
            break
        cur = ak.where(same, mo[safe], cur)
    else:
        raise RuntimeError("ancestor walk did not end")
    ok = cur >= 0
    is_zd = ok & (pid[ak.where(ok, cur, 0)] == 32)
    return lep & is_zd


res = {k: [] for k in ["file_idx", "run", "lumi", "event", "n_zd_lep"] + [f"n_acc_pt{t}" for t in THR]}
for i, f in enumerate(files):
    ev = uproot.open(f)["Events"].arrays(BR)
    sel = zd_leptons(ev)
    # pT and eta from the full-precision momentum (GenPart_px/py/pz of the EXO customisation), as
    # coffea's GenParticle computes them; GenPart_pt is stored with a few mantissa bits only
    px, py, pz = ev.GenPart_px[sel], ev.GenPart_py[sel], ev.GenPart_pz[sel]
    pt = np.hypot(px, py)
    eta = np.arcsinh(pz / pt)
    res["file_idx"].append(np.full(len(ev), i))
    res["run"].append(ak.to_numpy(ev.run)); res["lumi"].append(ak.to_numpy(ev.luminosityBlock))
    res["event"].append(ak.to_numpy(ev.event)); res["n_zd_lep"].append(ak.to_numpy(ak.num(pt)))
    for t in THR:
        res[f"n_acc_pt{t}"].append(ak.to_numpy(ak.sum((abs(eta) < 2.4) & (pt > t), axis=1)))
res = {k: np.concatenate(v) for k, v in res.items()}
np.savez_compressed(out, files=np.array(files), **res)
n = len(res["event"])
print(sample, f"files {len(files)} events {n}; zd leptons per event:",
      dict(zip(*np.unique(res["n_zd_lep"], return_counts=True))),
      "; >=4 in |eta|<2.4: " + " ".join(f"pT>{t} {np.mean(res[f'n_acc_pt{t}'] >= 4):.4f}" for t in THR))
