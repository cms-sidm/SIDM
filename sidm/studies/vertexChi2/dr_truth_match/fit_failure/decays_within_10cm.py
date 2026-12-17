"""Mu-type LJs whose dark photon decays within 10 cm: the pair content and its no-vertex fraction
per mediator mass.

usage: python decays_within_10cm.py IN_DIR OUT_DIR

IN_DIR is the group-area directory vertexChi2_fit_failure_inputs/decays_10cm/, holding the per-LJ
records job_*.parquet: every gen-matched mu-type LJ with generated Lxy < 10 cm of the 180 samples
of the v10 grid, selection base_ljDisplacementIso_cosAlpha (sample, vtx_chi2, n_mu, the types of
the two leading muons m0_type / m1_type, 0 = PF and 1 = DSA, gen_a_lxy). No vertex is
vtx_chi2 < 0. Content: three or more muons, else PF+PF, PF+DSA or DSA+DSA by the two muons.
Writes summary.txt and content_by_mass.csv to OUT_DIR and prints the summary.
"""
import glob
import sys
import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
files = sorted(glob.glob(f"{IN}/job_*.parquet"))
D = pd.concat([pd.read_parquet(f, columns=["sample", "vtx_chi2", "m0_type", "m1_type", "n_mu",
                                           "gen_a_lxy"]) for f in files], ignore_index=True)
D["M"] = D["sample"].str.split("_").str[1].str.replace("GeV", "").astype(int)
D["nv"] = (D.vtx_chi2 < 0).astype(int)
t = D.m0_type + D.m1_type
D["content"] = np.select([D.n_mu >= 3, t == 0, t == 1, t == 2],
                         ["three or more", "PF+PF", "PF+DSA", "DSA+DSA"], "?")
lines = [f"files {len(files)}, LJs {len(D)}, samples {D['sample'].nunique()}, "
         f"largest Lxy {D.gen_a_lxy.max():.2f} cm"]
k = D.groupby("content").nv.agg(["size", "sum", "mean"])
lines.append("LJs and no-vertex fraction by content\n" + k.round(4).to_string())
share = D.pivot_table(index="content", columns="M", values="nv", aggfunc="size") / D.groupby("M").size()
lines.append("share of each content per mediator mass (GeV)\n" + share.round(3).to_string())
f = D.pivot_table(index="content", columns="M", values="nv", aggfunc="mean")
lines.append("no-vertex fraction per content and mediator mass\n" + f.round(3).to_string())
rows = D.groupby(["M", "content"]).nv.agg(n_lj="size", n_no_vertex="sum").reset_index()
rows.to_csv(f"{OUT}/content_by_mass.csv", index=False)
txt = "\n".join(lines) + "\n"
open(f"{OUT}/summary.txt", "w").write(txt)
print(txt, end="")
