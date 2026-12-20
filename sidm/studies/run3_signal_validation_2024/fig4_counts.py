"""Figure 4, step 2: sums the per-job rows of fig4_xclean_rows.py into the binned counts the figure reads
(fig4_counts.json, committed, so the figure redraws without EOS) and the totals a caption quotes (fig4_numbers.json).

Per bin of generated Lxy and of dR to the nearest PF muon, and per decay-length group (0.3 cm, 3 cm, all):
n selected DSA muons, kept by each side, and the two kinds of disagreement. The totals are checked against the
short_lxy report (requirement A table of short_lxy/README.md): 156,632 muons, 156,266 same decision, 145 removed by
the reference and kept by ours, 221 the other way; a mismatch stops the script.
Also: per axis, the binomial chi2 of the kept fractions of the 0.3 cm group against the 3 cm group (bins with at
least 200 muons in each; the muons of one event are treated as independent, so positive correlations between
them would lower it).

usage: python -I fig4_counts.py ROWS_DIR JOBS OUT_DIR
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.stats import chi2 as chi2_dist

ROWS, JOBS, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
LXY_EDGES = [0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0]   # cm
DR_EDGES = [1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 2.0, 6.0]
EXPECT = dict(n=156632, same=156266, refrem_ourskept=145, refkept_oursrem=221)   # short_lxy report, all groups

group_of = {}
njobs = 0
for line in open(JOBS):
    w = line.split()
    if w:
        group_of[w[0]] = w[1]
        njobs += len(w) - 2

acc = {g: {k: [] for k in ("keep_ref", "keep_ours", "lxy", "lxy0", "dr_pf", "dr_pf_ours", "cls")} for g in ("0.3cm", "3cm")}
meta = []
files = sorted(glob.glob(os.path.join(ROWS, "*.npz")))
if len(files) != njobs:
    sys.exit(f"{len(files)} row files for {njobs} jobs")
for f in files:
    z = np.load(f, allow_pickle=True)
    m = z["meta"].item()
    meta.append(m)
    for k in acc[m["group"]]:
        acc[m["group"]][k].append(z[k])
acc = {g: {k: np.concatenate(v) for k, v in d.items()} for g, d in acc.items() if d["keep_ref"]}
acc["all"] = {k: np.concatenate([d[k] for d in acc.values()]) for k in next(iter(acc.values()))}


def table(d, mask=None):
    m = np.ones(len(d["keep_ref"]), bool) if mask is None else mask
    r, o = d["keep_ref"][m], d["keep_ours"][m]
    return dict(n=int(m.sum()), kept_ref=int(r.sum()), kept_ours=int(o.sum()), same=int((r == o).sum()),
                refrem_ourskept=int((~r & o).sum()), refkept_oursrem=int((r & ~o).sum()))


def binned(d, x, edges):
    i = np.searchsorted(edges, x, side="right") - 1
    return [table(d, i == b) for b in range(len(edges) - 1)]


counts = dict(lxy_edges_cm=LXY_EDGES, dr_edges=DR_EDGES, groups={})
numbers = dict(samples=len(group_of), jobs=len(meta), events_common=sum(m["events_common"] for m in meta),
               events_dsa_count_differs=sum(m["events_dsa_count_differs"] for m in meta),
               selection_differs_rows=sum(m["selection_differs"] for m in meta),
               dsa_selected_not_close=sum(m.get("dsa_selected_not_close", 0) for m in meta), groups={})
for g, d in acc.items():
    lxy = d["lxy"]
    dr = np.clip(d["dr_pf"], DR_EDGES[0], None)          # dR below 1e-4 goes into the first bin
    nopf = ~np.isfinite(d["dr_pf"])
    counts["groups"][g] = dict(lxy=binned(d, np.where(lxy >= 0, np.clip(lxy, LXY_EDGES[0], None), -1), LXY_EDGES),
                               dr=binned(d, np.where(nopf, -1, dr), DR_EDGES))
    t = table(d)
    t["no_generated_match"] = table(d, d["cls"] < 0)
    t["lxy_above_last_edge"] = table(d, lxy >= LXY_EDGES[-1])
    t["no_good_pf_muon_in_event"] = table(d, nopf)
    t["dr_pf_above_last_edge"] = table(d, np.isfinite(d["dr_pf"]) & (d["dr_pf"] >= DR_EDGES[-1]))
    t["duplicates"] = table(d, d["cls"] == 0)
    t["distinct"] = table(d, d["cls"] == 1)
    t["dr_pf_side_differs_1e-3"] = int((np.abs(np.nan_to_num(d["dr_pf"] - d["dr_pf_ours"], nan=0.0)) > 1e-3).sum())
    t["lxy_origin_vs_genvtx_bin_0p1cm_differs"] = int(((d["lxy"] < 0.1) != (d["lxy0"] < 0.1)).sum())
    numbers["groups"][g] = t

# Do the two decay-length groups keep the same fraction per bin? Binomial chi2 of the kept fractions, bins with
# >= MIN_GROUP muons in each group, ndf = bins; the muons of one event are treated as independent.
MIN_GROUP = 200
numbers["groups_0p3_vs_3cm"] = {}
for axis in ("lxy", "dr"):
    numbers["groups_0p3_vs_3cm"][axis] = {}
    for side in ("kept_ref", "kept_ours"):
        b1, b2 = counts["groups"]["0.3cm"][axis], counts["groups"]["3cm"][axis]
        terms = []
        for x, y in zip(b1, b2):
            if min(x["n"], y["n"]) < MIN_GROUP:
                continue
            f1, f2 = x[side] / x["n"], y[side] / y["n"]
            var = f1 * (1 - f1) / x["n"] + f2 * (1 - f2) / y["n"]
            terms.append((f1 - f2) ** 2 / var if var > 0 else 0.0)
        numbers["groups_0p3_vs_3cm"][axis][side] = dict(chi2=round(float(sum(terms)), 1), bins=len(terms),
                                                        p=float(f"{chi2_dist.sf(sum(terms), len(terms)):.2g}"))

a = numbers["groups"]["all"]
bad = {k: (a[k], v) for k, v in EXPECT.items() if a[k] != v}
numbers["check_vs_short_lxy_report"] = "reproduced" if not bad else f"MISMATCH {bad}"
os.makedirs(OUT, exist_ok=True)
json.dump(counts, open(os.path.join(OUT, "fig4_counts.json"), "w"), indent=1)
json.dump(numbers, open(os.path.join(OUT, "fig4_numbers.json"), "w"), indent=1)
print(json.dumps({g: {k: v for k, v in t.items() if not isinstance(v, dict)} for g, t in numbers["groups"].items()}, indent=1))
print("check against the short_lxy report:", numbers["check_vs_short_lxy_report"])
if bad:
    sys.exit(1)
