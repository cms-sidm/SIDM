"""Outcome of the stored 2018 vertex by the kind of the two muons, from the per-LJ records of extract.py.

usage: stored_by_kind.py RECORDS_2MU2E RECORDS_4MU > track_choice/stored_by_kind.txt

The records are those of ../condor/job_args.txt (sixteen 2Mu2E samples) and ../condor/job_args_4mu.txt (nine 4Mu
samples at m_Zd = 5 GeV). Outcome: none (no stored vertex), poor (chi2/ndf >= 5), pass.
"""
import glob
import os
import sys

import pandas as pd

COLUMNS = ["sample", "vtx_chi2", "n_pf", "n_dsa", "gen_a_lxy", "n_gen_dau", "d1_pt", "d2_pt"]
KIND = {0: "PF+PF", 1: "PF+DSA", 2: "DSA+DSA"}


def load(folder):
    """LJs with at least two muons whose dark photon has both generated muons."""
    d = pd.concat([pd.read_parquet(f, columns=COLUMNS) for f in sorted(glob.glob(os.path.join(folder, "*.parquet")))],
                  ignore_index=True)
    d = d[(d.n_gen_dau == 2) & (d.n_pf + d.n_dsa >= 2)].copy()
    point = d["sample"].astype(str).str.split("_")
    d["M"] = point.str[1].str.replace("GeV", "").astype(int)
    d["mZd"] = point.str[2].str.replace("GeV", "").str.replace("p", ".").astype(float)
    d["kind"] = d.n_dsa.map(KIND).where(d.n_pf + d.n_dsa == 2, "3 or more")
    d["soft"] = d[["d1_pt", "d2_pt"]].min(axis=1)
    d["none"] = d.vtx_chi2 < 0
    d["poor"] = d.vtx_chi2 >= 5
    d["pass"] = ~d["none"] & ~d["poor"]
    return d


def table(d, by):
    """Outcomes per group, groups of at least 50 LJs."""
    g = d.groupby(by, observed=True).agg(n=("poor", "size"), none=("none", "mean"), poor=("poor", "mean"))
    print(g[g.n >= 50].round(3).to_string())


def mix(d):
    """m_Zd = 5 GeV: outcomes at 30-100 and 100-300 cm, and those of the first with the kinds of the second."""
    out = ["none", "poor", "pass"]
    rows = []
    for mass, q in d[d.mZd == 5].groupby("M"):
        near, far = q[q.gen_a_lxy.between(30, 100, "left")], q[q.gen_a_lxy.between(100, 300, "left")]
        if len(far) < 1000:
            continue
        share = far.kind.value_counts(normalize=True)
        moved = near.groupby("kind")[out].mean().reindex(share.index).mul(share, axis=0).sum()
        for name, v, n in (("30-100 cm", near[out].mean(), len(near)), ("100-300 cm", far[out].mean(), len(far)),
                           ("30-100 cm, kinds of 100-300 cm", moved, 0)):
            rows.append({"M": mass, "LJs": name, "n": n or "", **v.round(3)})
    print(pd.DataFrame(rows).to_string(index=False))


def main(folders):
    """Print the tables of both sample sets."""
    for name, folder in zip(("2Mu2E, sixteen samples", "4Mu, nine samples at m_Zd = 5 GeV"), folders):
        d = load(folder)
        print(f"===== {name}: {len(d)} LJs")
        two = d[d.kind != "3 or more"]
        print("by kind and Lxy [cm]")
        table(two, ["kind", pd.cut(two.gen_a_lxy, [0, 10, 30, 100, 300, 1000], right=False)])
        pf = two[(two.kind == "PF+PF") & (two.gen_a_lxy < 10)]
        print("PF+PF within 10 cm, by pT of the softer generated muon [GeV]")
        table(pf, ["mZd", pd.cut(pf.soft, [0, 20, 50, 100, 200, 5000])])
        print("m_Zd = 5 GeV, change of the kinds between 30-100 and 100-300 cm")
        mix(d)


if __name__ == "__main__":
    main(sys.argv[1:3])
