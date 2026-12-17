"""Dimuon vertex fits of the same generated Zd -> mu mu decays with different muon tracks.

usage: track_choice.py PAIR_DIR OUT_DIR

PAIR_DIR holds the text tables written by refit/PairRefit.cc (one 2018 AODSIM sample, files aod18_*.txt)
and refit/PairRefitMini.cc (2024 signal MiniAOD, one file per sample), each with a .dsa companion for the
pairs of one PF and one DSA muon. One row is one generated decay whose two muons are reconstructed.
Tracks: prod  the track MuonVertexTableProducer fits (combined track of a global muon),
        inner the tracker track, tunep the TuneP track.
Outcome: none (no valid vertex), poor (chi2/ndf >= 5), pass. The producer's 15 cm cut on the distance of
closest approach is not applied. Writes summary.txt and points.csv to OUT_DIR.
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

TRACKS = ("prod", "inner", "tunep")


def outcome(d, v):
    """None, poor and pass fractions of the fits with track choice v."""
    ok = d["v_" + v] == 1
    poor = ok & (d["c_" + v] >= 5)
    return {"none_" + v: (~ok).mean(), "poor_" + v: poor.mean(), "pass_" + v: (ok & ~poor).mean()}


def row(d, tracks=TRACKS):
    """Number of pairs and the outcomes with each track choice."""
    r = {"n": len(d)}
    for v in tracks:
        r.update(outcome(d, v))
    return pd.Series(r)


def read(files):
    """Concatenate pair tables, dropping a decay that is in two files."""
    d = pd.concat([pd.read_csv(f, sep=" ") for f in files], ignore_index=True)
    return d.drop_duplicates([c for c in ("run", "lumi", "event", "lxy", "pt1", "pt2", "ptpf", "ptdsa") if c in d])


def load(pair_dir, suffix):
    """All samples with their mass point: 2018 AODSIM as one sample, 2024 one per file."""
    out = []
    aod = sorted(glob.glob(os.path.join(pair_dir, "aod18_*.txt" + suffix)))
    if aod:
        out.append(read(aod).assign(sample="2018 AODSIM", era=2018, M=500, mZd=1.2))
    for f in sorted(glob.glob(os.path.join(pair_dir, "SIDM_*.txt" + suffix))):
        m = re.search(r"MBs-(\d+)_MDp-(\w+)_ctau-(\w+)\.txt", f)
        d = read([f]).assign(sample=os.path.basename(f).split(".txt")[0], era=2024, M=int(m.group(1)),
                             mZd=float(m.group(2).replace("p", ".")))
        out.append(d)
    return pd.concat(out, ignore_index=True)


def main(pair_dir, out_dir):
    """Write the tables."""
    d = load(pair_dir, "")
    for k in "12":
        d["sel" + k] = ((d["pf" + k] == 1) & (d["loose" + k] == 1) & (d["muhits" + k] > 3) &
                        (d["rpt" + k] > 5) & (d["eta" + k].abs() < 2.4))
    a = d[d.sel1 & d.sel2].copy()
    a["soft"] = a[["pt1", "pt2"]].min(axis=1)
    near = a[a.lxy < 10]
    with open(os.path.join(out_dir, "summary.txt"), "w", encoding="utf-8") as out:
        def put(title, t):
            print("\n" + title + "\n" + t.round(3).to_string(), file=out)
        print("Pairs of two selected PF muons (loose ID, DT + CSC hits > 3, pT > 5 GeV, |eta| < 2.4), 4Mu.", file=out)
        print("decays with both muons reconstructed", len(d), " both selected", len(a), " Lxy < 10 cm", len(near), file=out)
        t = near.groupby(["era", "mZd", "M"]).apply(row)
        t.reset_index().round(5).to_csv(os.path.join(out_dir, "points.csv"), index=False)
        put("Lxy < 10 cm, by mass point", t)
        put("by Lxy [cm], 2024", a[a.era == 2024].groupby(
            ["mZd", pd.cut(a[a.era == 2024].lxy, [0, 10, 30, 60, 100])], observed=True).apply(row))
        n24 = near[near.era == 2024]
        put("Lxy < 10 cm, by pT of the softer generated muon [GeV], 2024", n24.groupby(
            ["mZd", pd.cut(n24.soft, [0, 20, 50, 100, 200, 5000])], observed=True).apply(row))
        r = []
        for (era, m), q in near.groupby(["era", "mZd"]):
            s = pd.concat([q[[c + k for c in ("gdz", "gdze", "idz", "idze", "gd0", "gd0e", "id0", "id0e", "pt")]]
                          .rename(columns=lambda c: c[:-1]) for k in "12"])
            for lo, hi in ((0, 50), (50, 100), (100, 200), (200, 5000)):
                u = s[(s.pt >= lo) & (s.pt < hi)]
                r.append({"era": era, "mZd": m, "pT": f"{lo}-{hi}", "n": len(u), **{
                    c: ((u[c] / u[c + "e"]).abs() > 3).sum() / (u[c] / u[c + "e"]).notna().sum() if len(u) else np.nan
                    for c in ("gdz", "idz", "gd0", "id0")}})
        put("Lxy < 10 cm, single muons: share more than 3 sigma from the generated decay point, along z (dz) and in the\n"
            "transverse plane (d0), for the global (g) and the tracker (i) track, by generated pT [GeV]",
            pd.DataFrame(r).set_index(["era", "mZd", "pT"]))
        p = load(pair_dir, ".dsa")
        p = p[p.lxy < 10]
        put("Pairs of one selected PF muon and one selected DSA muon, Lxy < 10 cm (prod: the PF muon's combined track)",
            p.groupby(["era", "mZd", "M"]).apply(lambda q: row(q, ("prod", "inner"))))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
