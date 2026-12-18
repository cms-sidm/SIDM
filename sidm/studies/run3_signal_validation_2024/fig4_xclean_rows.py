"""Figure 4, step 1 (LPC): per selected DSA muon, the cross-cleaning decision taken on the columns rebuilt from
MiniAOD tracks (our ntuple, <NAME>_2024_<job>_SIDMNANO.root) and on the AOD-level inputs (the EXONanoAOD the same
chain job wrote, <NAME>_2024_<job>.root, segment count nDTSegments + ceil(trkNumCSCHits / 6)), with the generated
transverse decay length of the matched muon and the distance to the nearest PF muon.

The decision is cut "all" of sidm/definitions/cuts.py as re-implemented in g_vs_ref.py of the MiniAOD-ntuple study's
pre-registered test (sidm/studies/run3_miniaod_ntuples/frozen_test/tools/; decide,
"keep_nv": no eta-phi veto), read with its load(); the event join, the row check and the selection (pt > 10 GeV,
|eta| < 2.4, displacedID, on both sides) are those of g_vs_ref.py and truth_g3d.py. Every job numbers its events
1..500 (run 1, lumi 1), so the two files are joined job by job, never across jobs.

Per DSA muon (one npz per job, rows/<NAME>_<job>.npz):
  keep_ref, keep_ours  decision of each side (True = kept)
  lxy      generated transverse decay length [cm]: transverse distance between the generated muon matched to the DSA
           muon (nearest status-1 muon within dR < 0.3, same charge, as truth_g3d.py) and the generated primary
           vertex (GenVtx_x, GenVtx_y); -1 when no generated muon matches
  lxy0     the same from the origin, as the Lxy bins of that test (beam spot at (0.028, -0.017) cm in 2024)
  dr_pf    dR (momentum direction at the vertex) to the nearest PF muon passing the cross-cleaning's PF cuts
           (looseId, pT > 5 GeV, |eta| < 2.4, DT + CSC hits > 3), reference side; inf when the event has none
  dr_pf_ours  the same with our ntuple's PF muons
  cls      0 duplicate (a good PF muon matches the same generated muon), 1 distinct, -1 no generated match

usage: python -I fig4_xclean_rows.py TOOLS OUTDIR JOBS [NPROC]
  TOOLS  frozen_test/tools of the MiniAOD-ntuple study (g_vs_ref.py), JOBS the short_lxy job list (NAME GROUP j000 ...)
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import awkward as ak
import uproot

TOOLS, OUT, JOBS = sys.argv[1], sys.argv[2], sys.argv[3]
NPROC = int(sys.argv[4]) if len(sys.argv) > 4 else 6
sys.path.insert(0, TOOLS)
import g_vs_ref as gv  # noqa: E402  # pylint: disable=import-error,wrong-import-position

EOS = "root://cmseos.fnal.gov//store/user/murtazas/SIDM/run3_signal_miniaod/2024"
GEN = ["GenPart_pdgId", "GenPart_status", "GenPart_eta", "GenPart_phi", "GenPart_vx", "GenPart_vy",
       "GenVtx_x", "GenVtx_y", "DSAMuon_charge", "Muon_charge"]
MATCH_DR = 0.3


def nearest(eta, phi, q, geta, gphi, gq):
    """Index of the nearest generated muon within MATCH_DR with the same charge (-1 if none), per row of (eta, phi, q)."""
    p = ak.cartesian({"r": ak.zip({"eta": eta, "phi": phi, "q": q}),
                      "g": ak.zip({"eta": geta, "phi": gphi, "q": gq})}, nested=True)
    dr = np.hypot(p.r.eta - p.g.eta, gv.dphi(p.r.phi, p.g.phi))
    dr = ak.where(p.r.q == p.g.q, dr, np.inf)
    j = ak.argmin(dr, axis=2, keepdims=True)
    drmin = ak.fill_none(ak.firsts(dr[j], axis=2), np.inf)
    return ak.where(drmin < MATCH_DR, ak.fill_none(ak.firsts(j, axis=2), -1), -1)


def nearest_dr(eta, phi, meta, mphi, good):
    p = ak.cartesian({"d": ak.zip({"eta": eta, "phi": phi}),
                      "m": ak.zip({"eta": meta, "phi": mphi, "good": good})}, nested=True)
    dr = np.hypot(p.d.eta - p.m.eta, gv.dphi(p.d.phi, p.m.phi))
    dr = ak.where(p.m.good, dr, np.inf)
    return ak.fill_none(ak.min(dr, axis=2), np.inf)


def good_pf(a):
    return (a.Muon_looseId > 0) & (a.Muon_pt > 5) & (abs(a.Muon_eta) < 2.4) & (a.Muon_trkNumDTHits + a.Muon_trkNumCSCHits > 3)


def one(task):
    name, group, job = task
    out = os.path.join(OUT, "rows", f"{name}_{job}.npz")
    if os.path.exists(out):
        return out, "exists"
    ref = f"{EOS}/{name}/{name}_2024_{job}.root"
    ours = f"{EOS}/{name}/{name}_2024_{job}_SIDMNANO.root"
    R = gv.load([ref], nseg_ceil6=True)
    G = gv.load([ours])
    X = uproot.open(ref)["Events"].arrays(GEN + ["event"])
    # gv.load reads every event of the one file in file order; X must line up with R row by row
    if len(X) != len(R) or not np.array_equal(ak.to_numpy(X.event), ak.to_numpy(R.event)):
        raise RuntimeError(f"{name} {job}: generator table and reference table are not aligned")
    kR, kG = gv.keyrec(R), gv.keyrec(G)
    if len(np.unique(kR)) != len(kR) or len(np.unique(kG)) != len(kG):
        raise RuntimeError(f"{name} {job}: repeated event keys within one file")
    _, iR, iG = np.intersect1d(kR, kG, return_indices=True)
    R, G, X = R[iR], G[iG], X[iR]
    same_n = ak.to_numpy(ak.num(R.DSAMuon_pt) == ak.num(G.DSAMuon_pt))
    R, G, X = R[same_n], G[same_n], X[same_n]
    close = ((abs(R.DSAMuon_pt - G.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - G.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, G.DSAMuon_phi)) < 1e-3))
    dR_, dG_ = gv.decide(R), gv.decide(G)
    base = dR_["sel"] & dG_["sel"] & close

    gm = (abs(X.GenPart_pdgId) == 13) & (X.GenPart_status == 1)
    geta, gphi = X.GenPart_eta[gm], X.GenPart_phi[gm]
    gq = -np.sign(X.GenPart_pdgId[gm])
    gvx, gvy = X.GenPart_vx[gm], X.GenPart_vy[gm]
    jd = nearest(R.DSAMuon_eta, R.DSAMuon_phi, X.DSAMuon_charge, geta, gphi, gq)
    gR = good_pf(R)
    jp = nearest(R.Muon_eta[gR], R.Muon_phi[gR], X.Muon_charge[gR], geta, gphi, gq)
    dp = ak.cartesian({"d": jd, "p": jp}, nested=True)
    dup = ak.fill_none(ak.any(dp.d == dp.p, axis=2), False) & (jd >= 0)
    cls = ak.where(jd < 0, -1, ak.where(dup, 0, 1))
    js = ak.where(jd >= 0, jd, 0)
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), 0.0)
    mx, my = pad(gvx)[js], pad(gvy)[js]
    lxy = ak.where(jd >= 0, np.hypot(mx - X.GenVtx_x, my - X.GenVtx_y), -1.0)
    lxy0 = ak.where(jd >= 0, np.hypot(mx, my), -1.0)

    f = lambda x: ak.to_numpy(ak.flatten(x[base]))
    rows = dict(keep_ref=f(dR_["keep_nv"]), keep_ours=f(dG_["keep_nv"]), lxy=f(lxy).astype(np.float32),
                lxy0=f(lxy0).astype(np.float32),
                dr_pf=f(nearest_dr(R.DSAMuon_eta, R.DSAMuon_phi, R.Muon_eta, R.Muon_phi, gR)).astype(np.float32),
                dr_pf_ours=f(nearest_dr(G.DSAMuon_eta, G.DSAMuon_phi, G.Muon_eta, G.Muon_phi, good_pf(G))).astype(np.float32),
                cls=f(cls).astype(np.int8), pt=f(R.DSAMuon_pt).astype(np.float32), eta=f(R.DSAMuon_eta).astype(np.float32))
    meta = dict(name=name, group=group, job=job, events_ref=int(len(kR)), events_ours=int(len(kG)),
                events_common=int(len(iR)), events_dsa_count_differs=int((~same_n).sum()),
                selection_differs=int(ak.sum((dR_["sel"] != dG_["sel"]))),
                # selected on both sides but with no DSA muon of the other side at the same (pT, eta, phi)
                dsa_selected_not_close=int(ak.sum(dR_["sel"] & dG_["sel"] & ~close)))
    np.savez_compressed(out + ".tmp.npz", meta=np.array(meta, dtype=object), **rows)
    os.replace(out + ".tmp.npz", out)
    return out, f"{len(rows['keep_ref'])} DSA muons"


if __name__ == "__main__":
    os.makedirs(os.path.join(OUT, "rows"), exist_ok=True)
    tasks = []
    for line in open(JOBS):
        w = line.split()
        if w:
            tasks += [(w[0], w[1], j) for j in w[2:]]
    with Pool(NPROC) as p:
        for path, msg in p.imap_unordered(one, tasks):
            print(os.path.basename(path), msg, flush=True)
