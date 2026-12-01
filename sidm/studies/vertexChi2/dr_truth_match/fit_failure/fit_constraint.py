"""DSA-DSA pairs, endcap against barrel: the start-point constraint of the vertex fit.

usage: python fit_constraint.py IN_DIR OUT_DIR

The dimuon-vertex producer fits a pair with KalmanVertexFitter, whose SequentialVertexFitter
(CMSSW_10_6_29) starts every iteration from the linearisation point with an isotropic error of
100 cm (a constraint), and tests convergence on the transverse shift of the vertex (0.01 cm, at
most 10 iterations). In transverse units that constraint is 100 sin(theta) cm for a pair at
polar angle theta, tighter for the endcap pairs, and scaling every track error of a pair by f is the same fit as the
constraint tightened by f. The refits below (fit_harness/: the fitter run on stored track
parameters) change those strengths and compare the failing fraction of endcap and barrel pairs.

IN_DIR is the group-area directory vertexChi2_fit_failure_inputs/dsa_pair_fit/, holding
- t12_pairs.parquet: the 25,368 DSA-DSA mu-type LJs of the sixteen 2Mu2E samples (opposite charge) whose emulated TTMD distance
  (lj_distance.py) is at most 15 cm (rowid, region barrel / endcap / overlap, ab = opening-angle bin,
  cross = whether the transverse circles of the two tracks cross, no_vtx = stored outcome);
- m16_all_dd.parquet: per LJ (rowid) sth, sin of the polar angle of the pair's summed momentum
  (aod_Q.parquet holds the same for the AODSIM pairs);
- harness/<variant>_pairs.tsv: the refit of those pairs from their NanoAOD track parameters, with
  the 5x5 correlations taken from the nearest AOD tracks (NanoAOD stores diagonal errors only):
  base (as produced), psin (every error times sin(theta): the constraint equal in transverse
  units), pswap (each region given the other region's median sin(theta)), rot_b2e / rot_e2b
  (pairs sheared to the other region's polar angle, transverse quantities kept), a<f> (every
  error times f);
- aodsim/aod_Q.parquet and aodsim/aod_<variant>_pairs.tsv: the same refits of the 9,907
  opposite-charge DSA-DSA pairs within dR < 0.4 of the one AODSIM sample
  (4Mu_500GeV_1p2GeV_19p0mm), with the full covariances.
A pair fails when its refit stores no vertex (stored == 0).

Endcap minus barrel is taken at fixed opening angle and crossing flag: cell differences weighted
by n_b n_e / (n_b + n_e), cells with at least 5 pairs of each region, binomial errors. Writes
summary.txt and variants.csv to OUT_DIR and prints the summary.
"""
import sys
import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
lines, rows = [], []


def out(s=""):
    lines.append(s)


def wd(df, y, cells, minn=5):
    """Endcap minus barrel of mean y at fixed cells; error; share of the two regions kept."""
    num = den = var = 0.; kept = 0
    for _, g in df.groupby(cells, observed=True):
        a = g[g.region == "barrel"][y]; b = g[g.region == "endcap"][y]
        if len(a) >= minn and len(b) >= minn:
            w = len(a) * len(b) / (len(a) + len(b)); fa, fb = a.mean(), b.mean()
            num += w * (fb - fa); den += w
            var += w * w * (fa * (1 - fa) / len(a) + fb * (1 - fb) / len(b)); kept += len(a) + len(b)
    n = df.region.isin(["barrel", "endcap"]).sum()
    return num / den, np.sqrt(var) / den, kept / n


def load(path):
    h = pd.read_csv(path, sep="\t")
    h = h[h.variant.str.endswith("/prod")]
    return h.assign(rowid=h.tag)[["rowid", "stored", "reason", "nSteps"]]


def variant(name, h, label):
    h = h.copy(); h["inv"] = 1 - h.stored
    fb = h[h.region == "barrel"].inv; fe = h[h.region == "endcap"].inv
    d, e, k = wd(h, "inv", ["ab", "cross"])
    rows.append(dict(sample_set=label, variant=name, n=len(h), n_fail=int(h.inv.sum()),
                     f_fail=h.inv.mean(), n_barrel=len(fb), fail_barrel=int(fb.sum()),
                     n_endcap=len(fe), fail_endcap=int(fe.sum()), endcap_minus_barrel=d,
                     err=e, kept=k))
    out(f" {name:12s} n {len(h)} failing {int(h.inv.sum())} = {h.inv.mean():.4f}  barrel "
        f"{int(fb.sum())}/{len(fb)} = {fb.mean():.4f}  endcap {int(fe.sum())}/{len(fe)} = "
        f"{fe.mean():.4f}  endcap - barrel at angle x crossing {d:+.4f} +- {e:.4f} (kept {k:.3f})")


t = pd.read_parquet(f"{IN}/t12_pairs.parquet")
out(f"2Mu2E DSA-DSA LJs: {len(t)}; regions {t.region.value_counts().to_dict()}")
sth = pd.read_parquet(f"{IN}/m16_all_dd.parquet", columns=["rowid", "sth"])
g = t.merge(sth, on="rowid", how="left")
out("median sin(theta) of the pair: " + ", ".join(
    f"{r} {g[g.region == r].sth.median():.3f}" for r in ("barrel", "endcap", "overlap")))
base = load(f"{IN}/harness/base_pairs.tsv").merge(t, on="rowid")
out(f"refit as produced against the stored outcome: {int(((1 - base.stored) == base.no_vtx).sum())} "
    f"of {len(base)} agree")
out()
out("Refits of the 2Mu2E pairs (NanoAOD track parameters, borrowed correlations)")
for v in ("base", "psin", "pswap", "rot_b2e", "rot_e2b", "a0p1", "a0p3", "a3", "a10"):
    variant(v, load(f"{IN}/harness/{v}_pairs.tsv").merge(t, on="rowid"), "2Mu2E")
out()
out("Refits of the AODSIM pairs (4Mu_500GeV_1p2GeV_19mm, full covariances)")
Q = pd.read_parquet(f"{IN}/aodsim/aod_Q.parquet").rename(columns={"tag": "rowid"}).drop(
    columns=["variant", "valid", "stored", "reason", "nSteps"], errors="ignore")
out("median sin(theta) of the pair: " + ", ".join(
    f"{r} {Q[Q.region == r].sth.median():.3f}" for r in ("barrel", "endcap", "overlap")))
for v in ("base", "psin", "pswap", "rot_b2e", "rot_e2b", "a0p1"):
    variant(v, load(f"{IN}/aodsim/aod_{v}_pairs.tsv").merge(Q, on="rowid"), "AODSIM")
pd.DataFrame(rows).to_csv(f"{OUT}/variants.csv", index=False, float_format="%.5g")
txt = "\n".join(lines) + "\n"
open(f"{OUT}/summary.txt", "w").write(txt)
print(txt, end="")
