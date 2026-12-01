"""DSA-DSA pairs without a stored vertex: the iteration limit of the vertex fit, and whether the
transverse circles of the two tracks cross.

usage: python fit_failure_mechanism.py IN_DIR OUT_DIR

IN_DIR is the group-area directory vertexChi2_fit_failure_inputs/dsa_pair_fit/, holding
- aodsim/oracle1.parquet: every DSA-DSA pair of the one AODSIM sample (4Mu_500GeV_1p2GeV_19p0mm,
  16,565 events) refitted by the instrumented producer (aodsim/ next to this script): emu_stored
  (its outcome), nano_stored (the outcome stored in the NanoAOD of the same events), the two
  vertex positions (x, y, z and nx, ny, nz);
- aodsim/interv_pairs.tsv: the crossing intervention on those pairs (opposite charge, dR < 0.4):
  nocross_orig / cross_orig are the pairs as reconstructed, tocross_move moves one track
  transversely by 0.5 cm so that the circles cross, tocross_ctrl moves it by the same amount
  perpendicular to that; touncross_* the reverse for crossing pairs;
- harness/base_pairs.tsv: the refit, as produced, of the 2Mu2E pairs below;
- t12_pairs.parquet and P_2mu2e_annot.parquet: the 25,368 DSA-DSA mu-type LJs of the sixteen
  2Mu2E samples (opposite charge) whose emulated TTMD distance (lj_distance.py) is at most
  15 cm (no_vtx, region, ang = opening angle,
  nocross = the transverse circles do not cross), with the generated daughters (d1_*, d2_*) and
  the two leading reconstructed muons (m0_*, m1_*).

The curvature classes: each of the two muons is matched to the nearer generated daughter in dR
(both within 0.1 and on distinct daughters); "reco below gen" means reconstructed pT below the
daughter's generated pT, i.e. a curvature overestimated in magnitude. Writes summary.txt to
OUT_DIR and prints it.
"""
import sys
import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
lines = []


def out(s=""):
    lines.append(s)


o = pd.read_parquet(f"{IN}/aodsim/oracle1.parquet")
both = (o.emu_stored == 1) & (o.nano_stored == 1)
close = np.sqrt((o.x - o.nx) ** 2 + (o.y - o.ny) ** 2 + (o.z - o.nz) ** 2) < 0.01
out("AODSIM, instrumented producer against the stored NanoAOD outcome")
out(f"   pairs {len(o)}; same outcome {int((o.emu_stored == o.nano_stored).sum())}; both stored "
    f"{int(both.sum())}, position within 0.01 cm {int((both & close).sum())}")
v = pd.read_csv(f"{IN}/aodsim/interv_pairs.tsv", sep="\t")
v["inv"] = 1 - v.valid
v["nv"] = 1 - v.stored
out("AODSIM, crossing intervention: invalid fits / pairs, and no stored vertex (invalid fit, or a")
out("valid one with the two tracks more than 15 cm apart) / pairs")
for name in ("nocross_orig", "tocross_move", "tocross_ctrl", "cross_orig", "touncross_move",
             "touncross_ctrl"):
    x = v[v.variant == f"{name}/prod"]
    out(f"   {name:15s} invalid {int(x.inv.sum())}/{len(x)} = {x.inv.mean():.3f}   "
        f"no stored vertex {int(x.nv.sum())}/{len(x)} = {x.nv.mean():.3f}")
out()
t = pd.read_parquet(f"{IN}/t12_pairs.parquet")
h = pd.read_csv(f"{IN}/harness/base_pairs.tsv", sep="\t")
h = h[h.variant.str.endswith("/prod")].assign(rowid=lambda d: d.tag)[["rowid", "stored", "reason"]]
hb = h.merge(t, on="rowid")
out("2Mu2E DSA-DSA LJs, refit as produced")
out(f"   refit outcome equals the stored one for {int(((1 - hb.stored) == hb.no_vtx).sum())} of {len(hb)}")
fail = hb[hb.stored == 0]
out(f"   refits without a vertex {len(fail)}; at the iteration limit (reason 4) {int((fail.reason == 4).sum())}")
g = t.groupby("nocross").no_vtx.agg(["size", "sum", "mean"])
for k, lab in ((0, "circles cross"), (1, "circles do not cross")):
    out(f"   {lab:22s} no vertex {int(g.loc[k, 'sum'])}/{int(g.loc[k, 'size'])} = {g.loc[k, 'mean']:.4f}")
P = pd.read_parquet(f"{IN}/P_2mu2e_annot.parquet")
cols = ["rowid", "ang", "d1_pt", "d1_eta", "d1_phi", "d2_pt", "d2_eta", "d2_phi", "m0_pt", "m0_eta",
        "m0_phi", "m1_pt", "m1_eta", "m1_phi"]
j = t.merge(P[cols], on="rowid", how="left", validate="one_to_one")
j["band"] = pd.cut(j.ang, [0, 0.003, 0.01, 0.03, 0.1, 10], right=False)
out("   no-vertex fraction by opening angle (rad) and crossing")
tab = j.groupby(["band", "nocross"], observed=True).no_vtx.agg(["size", "sum", "mean"]).round(3)
out("      " + tab.to_string().replace("\n", "\n      "))


def dphi(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


def match(mu):
    best = None
    for d in ("d1", "d2"):
        dr = np.hypot(j[mu + "_eta"] - j[d + "_eta"], dphi(j[mu + "_phi"], j[d + "_phi"]))
        if best is None:
            best = (dr.copy(), j[d + "_pt"].copy(), pd.Series(d, index=j.index))
        else:
            use = dr < best[0]
            best = (np.where(use, dr, best[0]), np.where(use, j[d + "_pt"], best[1]),
                    np.where(use, d, best[2]))
    return best


d0, g0, w0 = match("m0"); d1, g1, w1 = match("m1")
ok = (d0 < 0.1) & (d1 < 0.1) & (w0 != w1)
j["below0"] = g0 > j.m0_pt; j["below1"] = g1 > j.m1_pt
k = j[ok].copy()
k["cls"] = np.where(k.below0 & k.below1, "both reco below gen",
                    np.where(~k.below0 & ~k.below1, "both reco above gen", "mixed"))
out()
out(f"Curvature classes: muons matched to distinct daughters within 0.1 for {len(k)} of {len(j)}")
tab = k[k.region.isin(["barrel", "endcap"])].groupby(["region", "cls"]).agg(
    n=("nocross", "size"), share_not_crossing=("nocross", "mean"), f_no_vertex=("no_vtx", "mean")).round(3)
out("   " + tab.to_string().replace("\n", "\n   "))
txt = "\n".join(lines) + "\n"
open(f"{OUT}/summary.txt", "w").write(txt)
print(txt, end="")
