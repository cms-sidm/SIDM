"""2Mu2E against 4Mu at Lxy 100 to 300 cm, m_Zd = 5 GeV: the no-vertex fraction with the number of
LJ muons above the trigger threshold held fixed.

usage: python final_state_threshold.py IN_DIR OUT_DIR

IN_DIR holds lj_cov_m100_to_200.parquet and lj_cov_m500_to_1000.parquet (group area:
vertexChi2_fit_failure_inputs/final_state/), one row per gen-matched mu-type LJ of the m_Zd = 5 GeV
samples of both final states (mediator masses 100 to 200 GeV and 500 to 1000 GeV), selection
base_ljDisplacementIso_cosAlpha. Columns used: fs (final state), nv (no stored vertex), lbin (Lxy
bin of the matched dark photon), dsa_cov_c (number of the two generated daughters with a DSA muon
on them, 0 to 2), mass (mediator mass), n_l2like (LJ muons with reconstructed pT > 23 GeV, and for
a DSA muon at least two segments: an offline stand-in for the L2 muon of the trigger; trigger bits
are not read), and the type, pT and segment count of the two leading muons (m0_*, m1_*; type 1 is
DSA).

Standardisation: the 4Mu fraction is the mean of the 4Mu fractions of the cells, weighted by the
share of the 2Mu2E LJs in each cell (cells present in both final states), compared with the 2Mu2E
fraction on those cells; errors binomial. Writes summary.txt to OUT_DIR and prints it.
"""
import sys
import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
cols = ["fs", "nv", "lbin", "dsa_cov_c", "mass", "n_l2like", "m0_type", "m1_type", "m0_pt", "m1_pt",
        "m0_nSegments", "m1_nSegments"]
t = pd.concat([pd.read_parquet(f"{IN}/{f}", columns=cols)
               for f in ("lj_cov_m100_to_200.parquet", "lj_cov_m500_to_1000.parquet")],
              ignore_index=True)
t["nv"] = t.nv.astype(int)
t["c"] = t.dsa_cov_c.astype(int)
t["nl2c"] = t.n_l2like.clip(upper=2)
lines = []


def out(s=""):
    lines.append(s)


def rate(x):
    n = len(x); k = x.nv.sum(); f = k / n
    return n, k, f, np.sqrt(f * (1 - f) / n)


def std(sub, keys):
    """2Mu2E fraction on the common cells, 4Mu standardised to the 2Mu2E cell mix, the 2Mu2E share
    kept and the 4Mu share kept."""
    a = sub[sub.fs == "2Mu2E"]; b = sub[sub.fs == "4Mu"]
    n2 = len(a); n4 = len(b)
    ga = a.groupby(keys).nv.agg(["size", "sum"]); gb = b.groupby(keys).nv.agg(["size", "sum"])
    w = ga["size"] / n2
    idx = w.index.intersection(gb.index); cov = w.loc[idx].sum()
    fb = gb.loc[idx, "sum"] / gb.loc[idx, "size"]
    pred = (w.loc[idx] * fb).sum() / cov
    var = ((w.loc[idx] / cov) ** 2 * fb * (1 - fb) / gb.loc[idx, "size"]).sum()
    a2 = ga.loc[idx]; f2 = a2["sum"].sum() / a2["size"].sum()
    e2 = np.sqrt(f2 * (1 - f2) / a2["size"].sum())
    return f2, e2, pred, np.sqrt(var), cov, gb.loc[idx, "size"].sum() / n4


def row(label, f2, e2, p, pe, cov, k4):
    out(f"{label:44s} 2Mu2E {f2:.4f} +- {e2:.4f}  4Mu {p:.4f} +- {pe:.4f}  4Mu - 2Mu2E "
        f"{p - f2:+.4f} +- {np.hypot(pe, e2):.4f}  kept 2Mu2E {cov:.3f} 4Mu {k4:.3f}")


s = t[t.lbin == "[100,300)"]
out("Lxy [100, 300) cm, m_Zd = 5 GeV")
out(f"LJs: 2Mu2E {(s.fs == '2Mu2E').sum()}, 4Mu {(s.fs == '4Mu').sum()}")
for fs in ("2Mu2E", "4Mu"):
    x = s[s.fs == fs]
    out(f"{fs}: share with two LJ muons above the threshold {(x.n_l2like >= 2).mean():.4f}")
out()
row("cells: DSA coverage x mass", *std(s, ["c", "mass"]))
row("cells: DSA coverage x mass x muons above", *std(s, ["c", "mass", "nl2c"]))
r = s[(s.fs == "2Mu2E") | (s.nl2c >= 2)]
f2, e2, p, pe, cov, k4 = std(r, ["c", "mass"])
out(f"4Mu restricted to two muons above ({(r.fs == '4Mu').sum()} LJs), cells coverage x mass: "
    f"4Mu - 2Mu2E {p - f2:+.4f} +- {np.hypot(pe, e2):.4f}")
for m in sorted(s.mass.unique()):
    f2, e2, p, pe, cov, k4 = std(r[r.mass == m], ["c"])
    out(f"   M = {m:g} GeV: {p - f2:+.4f} +- {np.hypot(pe, e2):.4f}")
out()
x = s[(s.fs == "4Mu") & (s.nl2c == 1)]
soft = np.minimum(x.m0_pt, x.m1_pt) <= 23
oneseg = ((x.m0_type == 1) & (x.m0_nSegments < 2)) | ((x.m1_type == 1) & (x.m1_nSegments < 2))
out(f"4Mu LJs with one muon above: {len(x)}; softer of the two leading below 23 GeV in "
    f"{soft.mean():.3f}, a DSA muon with fewer than two segments in {oneseg.mean():.3f}")
b = s[(s.fs == "4Mu") & (s.c == 2)]
a2 = b[b.nl2c == 2]; a1 = b[b.nl2c == 1]
w = a2.groupby("mass").size() / len(a2); f1 = a1.groupby("mass").nv.mean(); n1 = a1.groupby("mass").size()
out(f"4Mu, both daughters DSA-covered: two above {a2.nv.mean():.4f} ({len(a2)}); one above, at the "
    f"mass mix of the former, {(w * f1).sum():.4f} +- {np.sqrt(((w ** 2) * f1 * (1 - f1) / n1).sum()):.4f} "
    f"({len(a1)})")
out()
s3 = t[t.lbin == "[300,1000)"]
out("Lxy [300, 1000) cm")
row("cells: DSA coverage x mass", *std(s3, ["c", "mass"]))
row("cells: DSA coverage x mass x muons above", *std(s3, ["c", "mass", "nl2c"]))
txt = "\n".join(lines) + "\n"
open(f"{OUT}/summary.txt", "w").write(txt)
print(txt, end="")
