"""Pair input for DsaVtxDebug csv mode from the per-LJ records (lj_dca/out_*), and the per-LJ table.
For every LJ whose two leading muons are DSA (lj_distance.py 'all LJs'), the two DSA tracks in the producer's
order (lower DSA index first) with a covariance built from the stored errors (ptErr, etaErr, phiErr, dxyBSErr,
dzBSErr), one line per covariance variant:
  diag : no correlations
  tmpl : correlations from a template (json: per region bin the 5x5 correlation matrix of AOD DSA tracks)
usage: python make_pairs_records.py REC_DIR CLS_PARQUET OUT_PREFIX AOD_TRACKS_PARQUET METHODS(comma)
The covariance variants are those of corr_model.py (library: all AOD tracks)."""
import os, sys, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# lj_distance.py of dr_truth_match/
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
import lj_distance as L
import corr_model as CM

BS_ZERR = 0.013973  # reco::Vertex(beamspot).zError() of the 2018 MC GT, printed by DsaVtxDebug; dxyBSErr = hypot(dxyError, this)

def track_cov(pt, eta, phi, q, ptErr, etaErr, phiErr, dxyBSErr, dzBSErr, R):
    """5x5 covariance in (qoverp, lambda, phi, dxy, dsz) with diagonal from the stored errors and correlations R."""
    p = pt * np.cosh(eta); pz = pt * np.sinh(eta); cosl = 1.0 / np.cosh(eta)
    sl = etaErr * cosl
    sphi = phiErr
    sdxy = np.sqrt(max(dxyBSErr ** 2 - BS_ZERR ** 2, 1e-12))
    sdsz = np.sqrt(max(dzBSErr ** 2 - BS_ZERR ** 2, 1e-12)) * cosl
    a = pt * pt * p * p; b = pt * p * pz / q; c = pz * pz
    rho = R[0, 1]
    disc = (b * rho * sl) ** 2 - a * (c * sl * sl - ptErr ** 2)
    sq = (-b * rho * sl + np.sqrt(max(disc, 0.0))) / a
    if not np.isfinite(sq) or sq <= 0:
        sq = ptErr / (pt * p)
    s = np.array([sq, sl, sphi, sdxy, sdsz])
    return R * np.outer(s, s)

def region_bin(eta, tmpl):
    ae = abs(eta)
    for k, (lo, hi) in enumerate(tmpl["eta_edges"]):
        if lo <= ae < hi:
            return k
    return len(tmpl["eta_edges"]) - 1

def main():
    rec, cls, out = sys.argv[1:4]
    lib = CM.lib_from_aod(pd.read_parquet(sys.argv[4]))
    methods = sys.argv[5].split(",")
    r, nf = L.load(rec)
    r["emu_status"], r["emu"], r["emu_path"], r["legs"], cross = L.emulate(r, L.bz_parabolic)
    r["cx"], r["cy"], r["cz"] = cross
    dd = ((r.m0_type == 1) & (r.m1_type == 1) & (r.emu_status >= 0)).to_numpy()
    A, B, _, _ = L.ordered_states(r)
    idx = np.where(dd)[0]
    ang = np.full(len(r), np.nan)
    with np.errstate(invalid="ignore"):
        ang[idx] = L.angle_at(L._sub(A, idx), L._sub(B, idx), cross[:, idx], L.bz_parabolic)
    r["ang"] = ang
    L.sin_theta_pair(r)
    r["rowid"] = np.arange(len(r))
    m = L.derive(r, pd.read_parquet(cls))
    m["point"] = m.mass.astype(str) + "," + m.mzd.astype(str)
    m["ctau_mm"] = m["sample"].str.extract(r"_(\d+p\d+)mm")[0].str.replace("p", ".").astype(float)
    x = r[dd].copy()
    lines = []
    tr = {}
    for i in (0, 1):
        g = lambda f: x[f"m{i}_{f}"].values.astype(float)
        dxyErr = np.sqrt(np.maximum(g("dxyBSErr") ** 2 - CM.BS_ZERR ** 2, 1e-12))
        dzErr = np.sqrt(np.maximum(g("dzBSErr") ** 2 - CM.BS_ZERR ** 2, 1e-12))
        X = CM.features(g("pt"), g("eta"), g("ptErr"), g("etaErr"), g("phiErr"), dxyErr, dzErr, g("vx"), g("vy"),
                        g("vz"), g("trkNumPlanes"), g("trkNumDTHits"), g("trkNumCSCHits"))
        sg = (np.sign(g("eta")) * g("charge")).astype(int)
        tr[i] = dict(g={f: g(f) for f in ("charge", "pt", "eta", "phi", "vx", "vy", "vz", "chi2", "ndof", "ptErr",
                                          "etaErr", "phiErr")}, dxyErr=dxyErr, dzErr=dzErr,
                     R={me: CM.predict(me, lib, X, sg) for me in methods})
    first = np.where(x.m0_idx.values < x.m1_idx.values, 0, 1)
    rowid = x.rowid.values
    for n in range(len(x)):
        legs = [0, 1] if first[n] == 0 else [1, 0]
        for me in methods:
            parts = [str(rowid[n]), me]
            for i in legs:
                t = tr[i]; G = {k: v[n] for k, v in t["g"].items()}
                C = CM.track_cov(G["pt"], G["eta"], G["charge"], G["ptErr"], G["etaErr"], G["phiErr"], t["dxyErr"][n],
                                 t["dzErr"][n], t["R"][me][n])
                parts += CM.fmt_track(G["charge"], G["pt"], G["eta"], G["phi"], G["vx"], G["vy"], G["vz"], G["chi2"],
                                      G["ndof"], C)
            lines.append(" ".join(parts))
    with open(out + "_pairs_in.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    keep = ["rowid", "sample", "run", "lumi", "event", "mass", "mzd", "point", "ctau_mm", "n_mu", "m0_idx", "m1_idx",
            "m0_charge", "m1_charge", "m0_eta", "m1_eta", "vtx_chi2", "pv_n", "pv_normChi2", "pv_dca", "emu",
            "emu_status", "ang", "sth", "aeff", "cx", "cy", "cz", "gen_matched", "gen_a_lxy", "d1_eta", "d2_eta"]
    x[[c for c in keep if c in x.columns]].to_parquet(out + "_all_dd.parquet")
    mk = ["rowid", "content", "opp", "region", "lxy", "gen_dr", "cls", "no_vtx", "lslice", "gc", "ctau_mm", "point"]
    m[mk].to_parquet(out + "_derived.parquet")
    print("records", len(r), "files", nf, "DSA-DSA leading pairs", len(x), "pair lines", len(lines),
          "P", int(((m.content == "DSA-DSA") & m.opp).sum()))

if __name__ == "__main__":
    main()
