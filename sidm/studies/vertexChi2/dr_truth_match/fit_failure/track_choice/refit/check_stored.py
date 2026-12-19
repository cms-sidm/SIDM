"""Refit with the producer's tracks against the chi2 stored in LLPNanoAOD, decay by decay.

usage: check_stored.py PAIR_DIR RECORDS_DIR

PAIR_DIR holds the aod18_*.txt tables of PairRefit; RECORDS_DIR the per-LJ records (parquet) of the sample
4Mu_500GeV_1p2GeV_19p0mm. LJs of exactly two PF muons, decays within 10 cm, matched by luminosity block, event
and the pT of the softer generated muon.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

COLUMNS = ["sample", "lumi", "event", "vtx_chi2", "d1_pt", "d2_pt", "m0_type", "m1_type", "n_mu"]


def main(pair_dir, records_dir):
    """Print the agreement."""
    parts = (pd.read_parquet(f, columns=COLUMNS) for f in glob.glob(os.path.join(records_dir, "*.parquet")))
    s = pd.concat([d[d["sample"].astype(str) == "4Mu_500GeV_1p2GeV_19p0mm"] for d in parts])
    s = s[(s.n_mu == 2) & (s.m0_type + s.m1_type == 0)]
    d = pd.concat([pd.read_csv(f, sep=" ") for f in glob.glob(os.path.join(pair_dir, "aod18_*.txt"))])
    d = d[d.lxy < 10]
    d["soft"] = d[["pt1", "pt2"]].min(axis=1)
    s["soft_stored"] = s[["d1_pt", "d2_pt"]].min(axis=1).astype(float)
    m = s.merge(d, on=["lumi", "event"], suffixes=("_stored", ""))
    m = m[(m.soft - m.soft_stored).abs() < 0.03]
    chi2 = np.where(m.v_prod == 1, m.c_prod, -1)
    same = np.digitize(chi2, [0, 5]) == np.digitize(m.vtx_chi2, [0, 5])
    close = np.isclose(chi2, m.vtx_chi2, rtol=0.01, atol=0.005)
    print(f"decays in both {len(m)}, same outcome {same.sum()}, chi2 equal to 1% {close.sum()}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
