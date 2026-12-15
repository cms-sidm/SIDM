#!/usr/bin/env python3
"""Fraction of events of an unfiltered ntuple that pass the candidate trigger filters.

usage: python3 trigger_fractions.py LABEL=FILE.root [LABEL=FILE.root ...]

(a) the OR of the four L2 NoVtx paths of the selection, (b) (a) OR HLT_Mu37_TkMu27, (c) (b) OR HLT_IsoMu24. For
simulation (a genWeight branch present) also the fractions of the generator-weight sum, which is what the skim factor
of a filtered sample would be. A path missing from a file is reported and counts as not fired. Needs uproot and numpy.
"""
import sys

import numpy as np
import uproot

FOUR = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
        "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]
FILTERS = [("a", FOUR), ("b", FOUR + ["HLT_Mu37_TkMu27"]), ("c", FOUR + ["HLT_Mu37_TkMu27", "HLT_IsoMu24"])]

for arg in sys.argv[1:]:
    label, path = arg.split("=", 1)
    t = uproot.open(path)["Events"]
    keys = set(t.keys())
    paths = sorted({p for _, ps in FILTERS for p in ps})
    a = t.arrays([p for p in paths if p in keys], library="np")
    n = t.num_entries
    w = t["genWeight"].array(library="np") if "genWeight" in keys else None
    line = f"{label}: events {n}; missing paths {[p for p in paths if p not in keys]}"
    for name, ps in FILTERS:
        m = np.zeros(n, bool)
        for p in ps:
            if p in a:
                m |= a[p]
        line += f"; ({name}) {m.sum()} = {m.mean():.4f}"
        if w is not None:
            line += f" (weight sum {w[m].sum() / w.sum():.4f})"
    print(line)
