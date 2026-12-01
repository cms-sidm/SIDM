"""DSA-DSA pairs: the no-vertex fraction against the decay radius, and between the mass points
(1000, 5) and (500, 5) GeV, at fixed opening angle and fixed signed circle distance.

usage: python radius_and_mass.py IN_DIR OUT_DIR

IN_DIR is the group-area directory vertexChi2_fit_failure_inputs/dsa_pair_fit/, holding
t12_pairs.parquet (the 25,368 DSA-DSA mu-type LJs of the sixteen 2Mu2E samples (opposite charge)
whose emulated TTMD distance (lj_distance.py) is at most 15 cm; rowid, no_vtx, lxy, region, ab = opening-angle bin,
cross = whether the transverse circles of the two tracks cross, zg = the signed distance of the
two circles over its error, positive when they do not cross) and P_2mu2e_annot.parquet (rowid, mass,
mzd). zg is cut at -10, -5, -3, -2, -1, -0.5, 0, 0.5, 1, 2, 3, 5, 10.

A difference "b - a at fixed cells" is the sum over cells with at least min pairs of each of
w (f_b - f_a) / sum w, w = n_a n_b / (n_a + n_b), binomial errors; "kept" is the share of the
pairs of a and b in those cells. Writes summary.txt to OUT_DIR and prints it.
"""
import sys
import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
lines = []


def out(s=""):
    lines.append(s)


def wd(df, key, a, b, cells, minn=5, y="no_vtx"):
    num = den = var = 0.; kept = 0
    for _, g in df.groupby(cells, observed=True):
        A = g[g[key] == a][y]; B = g[g[key] == b][y]
        if len(A) >= minn and len(B) >= minn:
            w = len(A) * len(B) / (len(A) + len(B)); fa, fb = A.mean(), B.mean()
            num += w * (fb - fa); den += w
            var += w * w * (fa * (1 - fa) / len(A) + fb * (1 - fb) / len(B)); kept += len(A) + len(B)
    n = df[key].isin([a, b]).sum()
    return f"{num / den:+.4f} +- {np.sqrt(var) / den:.4f} (kept {kept / n:.3f})"


t = pd.read_parquet(f"{IN}/t12_pairs.parquet")
P = pd.read_parquet(f"{IN}/P_2mu2e_annot.parquet", columns=["rowid", "mass", "mzd"])
t = t.merge(P, on="rowid")
t["zb"] = pd.cut(t.zg, [-np.inf, -10, -5, -3, -2, -1, -0.5, 0, 0.5, 1, 2, 3, 5, 10, np.inf])
out(f"pairs {len(t)}; zg > 0 exactly when the circles do not cross: {bool(((t.zg > 0) == ~t.cross).all())}")
out()
m5 = t[(t.mzd == 5) & t.mass.isin([500, 1000])].copy()
m5["lc"] = pd.cut(m5.lxy, [0, 30, 60, 90, 120, 160, 200, 250, 300, 1e4])
out(f"(1000, 5) - (500, 5) GeV: pairs {(m5.mass == 500).sum()} at 500, {(m5.mass == 1000).sum()} at 1000")
for cells in (["ab", "cross"], ["ab", "zb"], ["lc", "ab", "zb"], ["ab", "zb", "region"]):
    for mn in (5, 30):
        out(f"   cells {' x '.join(cells):16s} min {mn:2d}: {wd(m5, 'mass', 500, 1000, cells, mn)}")
out()
t["rb"] = np.where((t.lxy >= 60) & (t.lxy < 110), "in",
                   np.where((t.lxy >= 200) & (t.lxy < 250), "out", "x"))
r = t[t.rb != "x"]
out(f"Lxy [200, 250) - [60, 110) cm: pairs {(r.rb == 'in').sum()} inner, {(r.rb == 'out').sum()} outer")
for cells in (["mzd"], ["mzd", "ab", "cross"], ["mzd", "ab", "zb"], ["mzd", "ab", "zb", "region"],
              ["mass", "mzd", "ab", "zb"]):
    out(f"   cells {' x '.join(cells):22s}: {wd(r, 'rb', 'in', 'out', cells)}")
out()
out(f"control, endcap - barrel at cells ab x zb: {wd(t, 'region', 'barrel', 'endcap', ['ab', 'zb'])}")
txt = "\n".join(lines) + "\n"
open(f"{OUT}/summary.txt", "w").write(txt)
print(txt, end="")
