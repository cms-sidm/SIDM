"""Load the aod-mode outputs of DsaVtxDebug and give every event a serial number (the dump keys (run, lumi, event)
repeat across the input files). Writes aod_tracks.parquet and aod_pairs.parquet."""
import sys, glob
import numpy as np
import pandas as pd

rundir, prefixes = sys.argv[1], sys.argv[2].split(",")
T, P = [], []
for pre in prefixes:
    t = pd.read_csv(f"{rundir}/{pre}_tracks.tsv", sep="\t")
    p = pd.read_csv(f"{rundir}/{pre}_pairs.tsv", sep="\t", keep_default_na=True)
    t["ev"] = np.cumsum(t["idx"].values == 0) - 1
    ntr = t.groupby("ev").size()
    ev_multi = ntr[ntr >= 2].index.values
    k = p["tag"].str.split(":", expand=True).astype(int)
    p["run"], p["lumi"], p["event"], p["i"], p["j"] = k[0], k[1], k[2], k[3], k[4]
    v0 = p["variant"].iloc[0]
    start = ((p["i"] == 0) & (p["j"] == 1) & (p["variant"] == v0)).values
    blk = np.cumsum(start) - 1
    assert blk.max() + 1 == len(ev_multi), (pre, blk.max() + 1, len(ev_multi))
    p["ev"] = ev_multi[blk]
    # consistency: event ids and pair counts agree
    tid = t.groupby("ev")[["run", "lumi", "event"]].first()
    chk = tid.loc[p["ev"]].values == p[["run", "lumi", "event"]].values
    assert chk.all(), pre
    npair = p[p.variant == v0].groupby("ev").size()
    assert (npair.values == (ntr.loc[npair.index] * (ntr.loc[npair.index] - 1) // 2).values).all()
    t["part"], p["part"] = pre, pre
    T.append(t); P.append(p)
T = pd.concat(T, ignore_index=True); P = pd.concat(P, ignore_index=True)
T.to_parquet(f"{rundir}/aod_tracks.parquet"); P.to_parquet(f"{rundir}/aod_pairs.parquet")
print("tracks", len(T), "events", T.groupby(["part", "ev"]).ngroups, "pair rows", len(P))
