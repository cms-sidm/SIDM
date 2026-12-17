"""Slim one extract_mid.py output to the records of mass_point_spread.py: gen-matched mu-type LJs whose dark photon
decays at generated Lxy in [10, 100) cm and whose generated dR (either definition: gen_dr_ref =
the histogram's children dR, or d1/d2 = final-state daughters) is in [0.01, 0.1). Flat columns:
the two leading muons with the track states lj_distance.leg() needs (DSA reference point, PF inner
track), plus the third muon's type/pt. Reads with pyarrow only.

usage: python slim_mid.py IN.parquet SAMPLE CHUNK OUT.parquet
Prints: SLIM sample chunk n_rows n_matched n_lxy n_kept
"""
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

IN, SAMPLE, CHUNK, OUT = sys.argv[1:5]
T = pq.read_table(IN)
n_all = T.num_rows


def col(name):
    return T.column(name).combine_chunks().to_numpy(zero_copy_only=False)


matched = col("gen_matched").astype(bool)
lxy = col("gen_a_lxy").astype(float)
in_l = matched & (lxy >= 10) & (lxy < 100)
d1e, d1p, d2e, d2p = (col(f).astype(float) for f in ("d1_eta", "d1_phi", "d2_eta", "d2_phi"))
dp = np.mod(d1p - d2p + np.pi, 2 * np.pi) - np.pi
gdr = np.hypot(d1e - d2e, dp)
gref = col("gen_dr_ref").astype(float)
keep = in_l & (((gdr >= 0.01) & (gdr < 0.1)) | ((gref >= 0.01) & (gref < 0.1)))
D = {"chunk": np.full(int(keep.sum()), int(CHUNK), dtype=np.int16)}
for f in ("run", "lumi", "event", "n_pf", "n_dsa", "n_gen_dau", "n_genAs_toMu", "d1_charge",
          "d2_charge", "pv_n"):
    D[f] = col(f)[keep]
for f in ("lj_pt", "lj_eta", "lj_phi", "vtx_chi2", "gen_a_pt", "gen_a_eta", "gen_a_phi",
          "gen_a_lxy", "gen_a_dr_lj", "gen_lxy_ref", "pv_dca", "pv_dcaStatus", "pv_isValid",
          "pv_normChi2", "o_a_lxy"):
    D[f] = col(f)[keep].astype(np.float32)
for f in ("d1_pt", "d1_eta", "d1_phi", "d2_pt", "d2_eta", "d2_phi", "gen_dr_ref", "mumu_dr_ref"):
    D[f] = col(f)[keep].astype(np.float64)
mu = T.column("muons").combine_chunks()
off = mu.offsets.to_numpy()
flat = mu.flatten()
nmu = np.diff(off)
D["n_mu"] = nmu[keep].astype(np.int16)
FULL = ("type", "pt", "eta", "phi", "charge", "idx", "isTracker", "isGlobal", "isStandalone",
        "innerPt", "innerEta", "innerPhi", "innerVx", "innerVy", "innerVz", "vx", "vy", "vz",
        "nSegments", "trkNumHits", "trkNumPlanes", "normChi2", "ptErr", "dxyBSErr", "dzBSErr",
        "displacedID")
fields = {f: flat.field(f).to_numpy(zero_copy_only=False) for f in FULL}
for i in range(3):
    idx = off[:-1] + i
    ok = idx < off[1:]
    safe = np.minimum(idx, max(len(flat) - 1, 0))
    for f in (FULL if i < 2 else ("type", "pt", "eta", "phi", "charge")):
        v = fields[f][safe].astype(np.float32) if len(flat) else np.zeros(len(ok), np.float32)
        D[f"m{i}_{f}"] = np.where(ok, v, -999).astype(np.float32)[keep]
df = pd.DataFrame(D)
df.insert(0, "sample", SAMPLE)
df.to_parquet(OUT, index=False)
print(f"SLIM {SAMPLE} {CHUNK} {n_all} {int(matched.sum())} {int(in_l.sum())} {len(df)}")
