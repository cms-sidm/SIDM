#!/usr/bin/env python3
"""Closure of the C++ maker against the offline evaluator of the successor definition.

usage: python3 closure_g2.py <maker_nano.root[,more]> <development|production> <evaluator_g2.root> [--show=N]

The evaluator file holds, per event, DSAMuon_G2_* (the successor: ten match slots, nSegments), DSAMuon_G_outerEta/Phi
and Muon_gOuterEta/Phi. The maker file holds the same quantities under DSAMuon_G_* / Muon_gOuter* (development layout)
or under the standard names DSAMuon_* / Muon_outerEta/Phi (production layout). Events are joined on run, lumi, event;
DSA and PF rows by position, after checking that their counts and DSA pt, eta, phi agree.

What is recomputed offline: the evaluator computes the ten match slots from the residuals of the auxiliary table of
the diagnostic build (d8734740). Its nSegments, DSA outer direction and PF outer direction are copies of the columns of
that build; for these three the closure compares the production layout with the diagnostic build, not with an offline
calculation.

Per DSA muon (selected or not): the ten slot values and nSegments must be equal, the outer direction equal (a
difference is counted apart, per value in float32 ulps and in absolute size). Per PF muon: the outer direction,
likewise. A muon counts as differing if a slot value or nSegments differs, or a direction component differs by more
than one float32 ulp of its value or 2.4e-7 (one ulp at pi), whichever is larger (the rounding of a stored angle; NaN
against a number differs, NaN on both sides does not). Events are joined on the set of keys of each side. The
comparison fails (exit 1, the RESULT line names what failed) if any of these is not zero: maker events missing in the
evaluator, evaluator events missing in the maker, repeated keys on either side, events with different DSA or PF muon
counts, DSA muons with different pt, eta or phi, differing muons; it also fails when no event or no DSA muon was
compared. With --show, the first N slot differences are printed. An unknown option exits with this text (code 2).
"""
import sys

import awkward as ak
import numpy as np
import uproot

SLOTS = [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
KEYS = ["run", "luminosityBlock", "event"]


def main(maker, layout, evalf, show):
    dp = "DSAMuon_G_" if layout == "development" else "DSAMuon_"
    mo = ("Muon_gOuterEta", "Muon_gOuterPhi") if layout == "development" else ("Muon_outerEta", "Muon_outerPhi")
    m = uproot.concatenate([f"{p}:Events" for p in maker.split(",")],
                           KEYS + ["DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "Muon_pt"]
                           + [dp + c for c in SLOTS + ["nSegments", "outerEta", "outerPhi"]] + list(mo))
    e = uproot.open(evalf)["Events"].arrays(KEYS + ["DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "Muon_pt",
                                                    "DSAMuon_G_outerEta", "DSAMuon_G_outerPhi", "Muon_gOuterEta", "Muon_gOuterPhi"]
                                            + ["DSAMuon_G2_" + c for c in SLOTS + ["nSegments"]])
    key = lambda a: list(zip(a.run.to_list(), a.luminosityBlock.to_list(), a.event.to_list()))
    km, ke = key(m), key(e)
    sm, se = set(km), set(ke)
    rep_m, rep_e = len(km) - len(sm), len(ke) - len(se)
    only_e, only_m = len(se - sm), len(sm - se)
    # join on keys present once on each side
    first = {}
    for i, k in enumerate(ke):
        first.setdefault(k, i)
    order = np.array([first[k] if k in se and k in sm else -1 for k in km])
    seen = set()
    for i, k in enumerate(km):  # a repeated maker key is joined once
        if order[i] >= 0:
            if k in seen:
                order[i] = -1
            seen.add(k)
    print(f"=== {maker} ({layout}) against {evalf}")
    print(f"events: maker {len(km)}, evaluator {len(ke)}; maker events missing in the evaluator {only_m},"
          f" evaluator events missing in the maker {only_e}; repeated keys maker {rep_m}, evaluator {rep_e}")
    if not (order >= 0).any():
        failed = (f"maker events missing in the evaluator {only_m}; evaluator events missing in the maker {only_e};"
                  f" repeated keys in the maker {rep_m}; repeated keys in the evaluator {rep_e}")
        print(f"RESULT: FAIL: no event compared (no key on both sides); {failed}")
        return 1
    m, e = m[order >= 0], e[order[order >= 0]]
    same_n = ak.to_numpy((ak.num(m.DSAMuon_pt) == ak.num(e.DSAMuon_pt)) & (ak.num(m.Muon_pt) == ak.num(e.Muon_pt)))
    n_count = int((~same_n).sum())
    print(f"events with different DSA or PF muon counts: {n_count}")
    m, e = m[same_n], e[same_n]
    f = lambda x: ak.to_numpy(ak.flatten(x))
    kin_bad = int(np.sum((f(m.DSAMuon_pt) != f(e.DSAMuon_pt)) | (f(m.DSAMuon_eta) != f(e.DSAMuon_eta)) | (f(m.DSAMuon_phi) != f(e.DSAMuon_phi))))
    n = len(f(m.DSAMuon_pt))
    bad = np.zeros(n, bool)
    for c in SLOTS + ["nSegments"]:
        bad |= f(m[dp + c]) != f(e["DSAMuon_G2_" + c])
    ulp = lambda a, b: (a != b) & (np.abs(a - b) <= np.abs(np.spacing(np.maximum(np.abs(a), np.abs(b)).astype(np.float32))))
    oe_m, op_m, oe_e, op_e = f(m[dp + "outerEta"]), f(m[dp + "outerPhi"]), f(e.DSAMuon_G_outerEta), f(e.DSAMuon_G_outerPhi)
    d_dir = (oe_m != oe_e) | (op_m != op_e)
    d_dir_ulp = d_dir & ~((oe_m != oe_e) & ~ulp(oe_m, oe_e)) & ~((op_m != op_e) & ~ulp(op_m, op_e))
    pe_m, pp_m, pe_e, pp_e = f(m[mo[0]]), f(m[mo[1]]), f(e.Muon_gOuterEta), f(e.Muon_gOuterPhi)
    p_dir = (pe_m != pe_e) | (pp_m != pp_e)
    p_dir_ulp = p_dir & ~((pe_m != pe_e) & ~ulp(pe_m, pe_e)) & ~((pp_m != pp_e) & ~ulp(pp_m, pp_e))
    sel = (f(m.DSAMuon_pt) > 10) & (np.abs(f(m.DSAMuon_eta)) < 2.4)
    print(f"DSA muons {n} (DSA kinematics differing: {kin_bad}); differing in slots or nSegments: {int(bad.sum())}"
          f" (of them pt > 10, |eta| < 2.4: {int((bad & sel).sum())}); outer direction differing beyond one ulp:"
          f" {int((d_dir & ~d_dir_ulp).sum())}, within one ulp: {int(d_dir_ulp.sum())}")
    print(f"PF muons {len(pe_m)}; outer direction differing beyond one ulp: {int((p_dir & ~p_dir_ulp).sum())},"
          f" within one ulp: {int(p_dir_ulp.sum())}")
    # absolute size of the direction differences; FLOAT_PI_ULP = one float32 ulp at pi (2.4e-7), the rounding of an
    # angle stored as float
    FLOAT_PI_ULP = float(np.spacing(np.float32(np.pi)))
    dabs = np.maximum(np.abs(oe_m - oe_e), np.abs(op_m - op_e)).astype(float)
    pabs = np.maximum(np.abs(pe_m - pe_e), np.abs(pp_m - pp_e)).astype(float)
    # tolerance per value: one float32 ulp of the value, but at least one ulp at pi (values near zero)
    tol = lambda a, b: np.maximum(np.abs(np.spacing(np.maximum(np.abs(a), np.abs(b)).astype(np.float32))).astype(float), FLOAT_PI_ULP)
    # per component: unequal, not within the tolerance, and not NaN on both sides (NaN against a number differs)
    comp = lambda a, b: (a != b) & ~(np.abs(a - b).astype(float) <= tol(a, b)) & ~(np.isnan(a) & np.isnan(b))
    over = lambda a1, b1, a2, b2: comp(a1, b1) | comp(a2, b2)
    big_d, big_p = over(oe_m, oe_e, op_m, op_e), over(pe_m, pe_e, pp_m, pp_e)
    print(f"direction differences: largest |d| DSA {dabs.max() if len(dabs) else 0:.3g}, PF {pabs.max() if len(pabs) else 0:.3g};"
          f" above max(1 ulp of the value, {FLOAT_PI_ULP:.3g}): DSA {int(big_d.sum())}, PF {int(big_p.sum())};"
          f" above {FLOAT_PI_ULP:.3g} in absolute size: DSA {int((dabs > FLOAT_PI_ULP).sum())}, PF {int((pabs > FLOAT_PI_ULP).sum())}")
    # a failed comparison: events or muons not compared, a slot or nSegments differing, a direction differing by more
    # than the float rounding of an angle
    parts = {"maker events missing in the evaluator": only_m, "evaluator events missing in the maker": only_e,
             "repeated keys in the maker": rep_m, "repeated keys in the evaluator": rep_e,
             "events with different DSA or PF muon counts": n_count, "DSA muons with different pt, eta or phi": kin_bad,
             "DSA muons differing in slots or nSegments": int(bad.sum()),
             "DSA muons with a direction above tolerance": int(big_d.sum()),
             "PF muons with a direction above tolerance": int(big_p.sum()),
             "no event compared (count 1 = true)": int(len(m) == 0), "no DSA muon compared (count 1 = true)": int(n == 0)}
    total = sum(parts.values())
    if show and bad.any():
        nd = ak.to_numpy(ak.num(m.DSAMuon_pt))
        evt = np.repeat(np.arange(len(m)), nd)
        idx = np.concatenate([np.arange(k) for k in nd]) if len(nd) else np.array([], int)
        for i in np.nonzero(bad)[0][:show]:
            E, M = e[evt[i]], m[evt[i]]
            j = idx[i]
            print(f"  run {E.run} lumi {E.luminosityBlock} event {E.event} DSA {j} pt {M.DSAMuon_pt[j]:.3f}:"
                  f" maker {[float(M[dp + c][j]) for c in SLOTS + ['nSegments']]}"
                  f" evaluator {[float(E['DSAMuon_G2_' + c][j]) for c in SLOTS + ['nSegments']]}")
    failed = "; ".join(f"{k} {v}" for k, v in parts.items() if v)
    print(f"RESULT: {'PASS, 0 differing' if total == 0 else 'FAIL: ' + failed}")
    return 1 if total else 0


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    unknown = [x for x in sys.argv[1:] if x.startswith("--") and not x.startswith("--show=")]
    if unknown:
        print(f"unknown option {unknown}", file=sys.stderr)
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    show = int(next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--show=")), "0"))
    if len(args) != 3 or args[1] not in ("development", "production"):
        sys.exit(__doc__)
    sys.exit(main(args[0], args[1], args[2], show))
