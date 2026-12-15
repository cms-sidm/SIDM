#!/usr/bin/env python3
"""Definition columns of two production-layout outputs of the same events (e.g. two global tags).

usage: python3 definition_diff.py <a.root[,more]> <b.root[,more]>

Per DSA muon: slot values and nSegments differing (all; selected = pt > 10, |eta| < 2.4, displacedID); largest outer
direction difference for DSA and PF muons; (DSA muon, slot) pairs with a valid PF index whose outer dR (DSA outer
direction against the slot's PF outer direction, -5 sentinel = infinite) lies on different sides of 0.1 in a and b.
"""
import sys

import awkward as ak
import numpy as np
import uproot

SLOTS = [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
K = ["run", "luminosityBlock", "event"]


def load(spec):
    cols = K + ["DSAMuon_pt", "DSAMuon_eta", "DSAMuon_displacedID", "DSAMuon_nSegments", "DSAMuon_outerEta",
                "DSAMuon_outerPhi", "Muon_outerEta", "Muon_outerPhi", "Muon_pt"] + ["DSAMuon_" + c for c in SLOTS]
    return uproot.concatenate([f"{p}:Events" for p in spec.split(",")], cols)


def outer_dr(e):
    """(n_dsa, 5) outer dR to the PF muon of each slot; nan where the slot has no PF muon."""
    out = []
    for k in range(1, 6):
        idx = ak.values_astype(e[f"DSAMuon_muonMatch{k}idx"], np.int64)
        valid = idx >= 0
        safe = ak.where(valid, idx, 0)
        pe = ak.fill_none(ak.pad_none(e.Muon_outerEta, 1), -5)[safe]
        pp = ak.fill_none(ak.pad_none(e.Muon_outerPhi, 1), -5)[safe]
        miss = ((e.DSAMuon_outerEta == -5) & (e.DSAMuon_outerPhi == -5)) | ((pe == -5) & (pp == -5))
        dphi = (e.DSAMuon_outerPhi - pp + np.pi) % (2 * np.pi) - np.pi
        dr = ak.where(miss, np.inf, np.hypot(e.DSAMuon_outerEta - pe, dphi))
        out.append(ak.to_numpy(ak.flatten(ak.where(valid, dr, np.nan))))
    return np.stack(out, axis=1)


def main(sa, sb):
    a, b = load(sa), load(sb)
    key = lambda x: list(zip(x.run.to_list(), x.luminosityBlock.to_list(), x.event.to_list()))
    pos = {k: i for i, k in enumerate(key(b))}
    o = np.array([pos.get(k, -1) for k in key(a)])
    print(f"events a {len(a)}, b {len(b)}, joined {int((o >= 0).sum())}")
    a, b = a[o >= 0], b[o[o >= 0]]
    same = ak.to_numpy((ak.num(a.DSAMuon_pt) == ak.num(b.DSAMuon_pt)) & (ak.num(a.Muon_pt) == ak.num(b.Muon_pt)))
    print(f"events with different DSA or PF muon counts: {int((~same).sum())}")
    a, b = a[same], b[same]
    f = lambda x: ak.to_numpy(ak.flatten(x))
    sel = (f(a.DSAMuon_pt) > 10) & (np.abs(f(a.DSAMuon_eta)) < 2.4) & (f(a.DSAMuon_displacedID) > 0)
    bad = np.zeros(len(sel), bool)
    for c in SLOTS + ["nSegments"]:
        bad |= f(a["DSAMuon_" + c]) != f(b["DSAMuon_" + c])
    dd = np.maximum(np.abs(f(a.DSAMuon_outerEta) - f(b.DSAMuon_outerEta)), np.abs(f(a.DSAMuon_outerPhi) - f(b.DSAMuon_outerPhi)))
    pd = np.maximum(np.abs(f(a.Muon_outerEta) - f(b.Muon_outerEta)), np.abs(f(a.Muon_outerPhi) - f(b.Muon_outerPhi)))
    dra, drb = outer_dr(a), outer_dr(b)
    ok = ~np.isnan(dra) & ~np.isnan(drb)
    flip = ok & ((dra > 0.1) != (drb > 0.1))
    print(f"DSA muons {len(sel)} (selected {int(sel.sum())}); slot or nSegments differing: {int(bad.sum())} (selected {int((bad & sel).sum())})")
    print(f"largest outer direction difference: DSA {dd.max():.3g} (DSA muons with any difference {int((dd > 0).sum())}),"
          f" PF {pd.max():.3g} (PF muons with any difference {int((pd > 0).sum())})")
    print(f"(DSA muon, slot) pairs with a PF muon in both: {int(ok.sum())}; outer dR on different sides of 0.1: {int(flip.sum())}"
          f" (selected DSA muons: {int((flip & sel[:, None]).sum())})")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
