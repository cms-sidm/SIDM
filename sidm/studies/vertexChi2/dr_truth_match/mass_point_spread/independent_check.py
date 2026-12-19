"""Independent recomputation of mass_point_spread.py from the per-LJ table it writes (LJ_TABLE).

Re-derives the cell variables from the raw columns, compares them with mass_point_spread.py's,
and redoes the direct standardisation with pandas group-bys (no code shared with it), then
compares chi2, rms, kept and cells with its steps.csv row by row.

usage: python independent_check.py LJ_TABLE STEPS_CSV
"""
import sys

import numpy as np
import pandas as pd

LJ_TABLE, STEPS = sys.argv[1:3]
T = pd.read_parquet(LJ_TABLE)
PTS = ["100/1.2", "150/1.2", "200/1.2", "500/1.2", "800/1.2", "1000/1.2", "500/5", "800/5", "1000/5"]
GROUPS = {"nine": PTS, "mZd=1.2": PTS[:6], "mZd=5": PTS[6:], "mZd=1.2 M>=200": PTS[2:6]}

# ---- 1. re-derive population and cell variables from the raw columns
s = T["sample"].str.split("_")
pt_ = s.str[1].str.replace("GeV", "").astype(int).astype(str) + "/" + \
    s.str[2].str.replace("GeV", "").str.replace("p", ".").astype(float).map(lambda x: f"{x:g}")
t = T.m0_type.fillna(-9) + T.m1_type.fillna(-9)
kind = np.select([t == 0, t == 1, t == 2], ["PF+PF", "PF+DSA", "DSA+DSA"], "?")
soft = pd.cut(np.minimum(T.d1_pt, T.d2_pt), [0, 10, 15, 20, 26, 35, 50, 75, 100, 150, np.inf],
              right=False, labels=False).fillna(-1).astype(int)
ae = ((T.d1_eta + T.d2_eta) / 2).abs()
reg = np.where(ae < 0.9, "barrel", np.where(ae > 1.2, "endcap", "overlap"))
mism = {
    "point": int((pt_ != T.point).sum()),
    "outside dR [0.02,0.05)": int(((T.gen_dr_ref < 0.02) | (T.gen_dr_ref >= 0.05)).sum()),
    "outside Lxy [10,100)": int(((T.gen_a_lxy < 10) | (T.gen_a_lxy >= 100)).sum()),
    "nv != (vtx_chi2<0)": int(((T.vtx_chi2 < 0).astype(int) != T.nv).sum()),
    "kind": int((kind != T.kind.to_numpy()).sum()),
    "kind == ?": int((kind == "?").sum()),
    "l5": int((np.floor(T.gen_a_lxy / 5).astype(int) != T.l5).sum()),
    "drf": int((np.floor((T.gen_dr_ref - 0.02) / 0.0025).astype(int) != T.drf).sum()),
    "soft": int((soft != T.soft).sum()),
    "reg": int((reg != T.reg.to_numpy()).sum()),
    "nmu3": int((np.minimum(T.n_mu, 3) != T.nmu3).sum()),
    "points not in the nine": int((~T.point.isin(PTS)).sum()),
}
print("records", len(T), "| mismatches vs mass_point_spread.py columns:", mism)

# ---- 2. raw fractions per point
raw = T.groupby("point").nv.agg(n="size", k="sum").reindex(PTS)
raw["f"] = raw.k / raw.n
pool = raw.k.sum() / raw.n.sum()
chi_raw = ((raw.f - pool) ** 2 / (pool * (1 - pool) / raw.n)).sum()
print(raw.round(4).to_string())
print(f"pooled {pool:.4f}; chi2 vs pooled {chi_raw:.1f}/8; max-min {raw.f.max() - raw.f.min():.4f}")


# ---- 3. direct standardisation, own implementation
def direct(keys, pts):
    d = T[T.point.isin(pts)]
    by = list(keys) + ["point"]
    g = d.groupby(by, observed=True).nv.agg(n="size", k="sum")
    if keys:
        n = g.n.unstack("point").reindex(columns=pts).fillna(0.0)
        k = g.k.unstack("point").reindex(columns=pts).fillna(0.0)
    else:
        n = pd.DataFrame([g.n.reindex(pts).fillna(0.0).to_numpy()], columns=pts)
        k = pd.DataFrame([g.k.reindex(pts).fillna(0.0).to_numpy()], columns=pts)
    full = (n > 0).all(axis=1)
    nf, kf = n[full], k[full]
    N, K = nf.sum(axis=1), kf.sum(axis=1)
    W, F = N / N.sum(), K / N
    f = (kf / nf).mul(W, axis=0).sum(axis=0)
    var = (1.0 / nf).mul(W ** 2 * F * (1 - F), axis=0).sum(axis=0)
    fbar = (f / var).sum() / (1 / var).sum()
    return dict(chi2=float(((f - fbar) ** 2 / var).sum()), rms=float(np.sqrt(((f - f.mean()) ** 2).mean())),
                kept=float(N.sum() / n.to_numpy().sum()), cells=int(full.sum()), f=f)


ref = pd.read_csv(STEPS)
VARS = [("fine decay length (5 cm)", ["l5"]), ("leading-pair kind", ["kind"]), ("fine dR (0.0025)", ["drf"]),
        ("soft gen muon pT", ["soft"]), ("DSA+DSA angle x crossing", ["abxc"]), ("barrel/overlap/endcap", ["reg"])]
steps = [("none", "single", [])] + [(lab, "single", k) for lab, k in VARS]
cum = []
for lab, k in VARS:
    cum = cum + k
    steps.append(("+ " + lab, "cumulative", list(cum)))
steps.append(("+ muons in LJ (2, 3+)", "cumulative", list(cum) + ["nmu3"]))
worst = 0.0
for gname, gp in GROUPS.items():
    print(f"\n[{gname}] step | here: chi2/ndf rms kept cells | mass_point_spread.py: chi2 rms kept cells")
    for lab, mode, keys in steps:
        if not keys and lab != "none":
            continue
        r = direct(keys, gp)
        qq = ref[(ref.group == gname) & (ref.step == lab) & (ref["mode"] == mode)]
        tail = "| (no row)"
        if len(qq):
            q = qq.iloc[0]
            if r["cells"] > 0:
                worst = max(worst, abs(r["chi2"] - q.chi2) / max(q.chi2, 1e-9), abs(r["kept"] - q.kept))
            tail = f"| {q.chi2:9.1f} {q.rms:.4f} {q.kept:.3f} {int(q.cells):5d}"
        print(f"  {mode[:4]} {lab:34s} | {r['chi2']:9.1f}/{len(gp) - 1} {r['rms']:.4f} {r['kept']:.3f} {r['cells']:5d} " + tail)
        if lab == "+ muons in LJ (2, 3+)" or lab == "none":
            print("      f per point:", " ".join(f"{p}:{v:.4f}" for p, v in r["f"].items()))
print(f"\nlargest relative chi2 difference or absolute kept difference vs mass_point_spread.py: {worst:.2e}")
