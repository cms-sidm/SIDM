#!/usr/bin/env python3
"""Compare two NanoAOD files event by event: every branch of the Events tree, events matched by (run, lumi, event).

usage: python3 compare_ntuples.py A.root B.root

Prints the events of each file, the branches only in one of them, the branches whose title (doc string) differs,
and per branch the number of events whose values differ (NaN equals NaN; a different array length counts as a
difference). Exit 0 when the event sets, branch sets and titles are equal and no value differs, 1 otherwise. Needs
uproot, awkward and numpy (the CMSSW_16_0_10 environment has them).
"""
import sys

import awkward as ak
import numpy as np
import uproot


def main():
    a_path, b_path = sys.argv[1:3]
    ta, tb = uproot.open(a_path)["Events"], uproot.open(b_path)["Events"]
    ka, kb = set(ta.keys()), set(tb.keys())
    key = ["run", "luminosityBlock", "event"]
    ia = ta.arrays(key, library="np")
    ib = tb.arrays(key, library="np")
    ida = list(zip(*(ia[k] for k in key)))
    idb = list(zip(*(ib[k] for k in key)))
    print(f"events: {a_path}: {len(ida)}, {b_path}: {len(idb)}")
    bad = 0
    if sorted(ida) != sorted(idb) or len(set(ida)) != len(ida):
        print("event sets differ (or an event appears twice)")
        bad += 1
    pos_b = {e: i for i, e in enumerate(idb)}
    order = np.array([pos_b[e] for e in ida if e in pos_b])
    print(f"branches: {len(ka)} and {len(kb)}; only in the first: {sorted(ka - kb)}; only in the second: {sorted(kb - ka)}")
    if ka != kb:
        bad += 1
    titles = [k for k in sorted(ka & kb) if ta[k].title != tb[k].title]
    print(f"branch titles (doc strings) that differ: {len(titles)} {titles[:10]}")
    if titles:
        bad += 1
    ndiff_branches, ndiff_values = 0, 0
    for k in sorted(ka & kb):
        va = ta[k].array(library="ak")
        vb = tb[k].array(library="ak")[order]
        if va.ndim == 1:
            xa, xb = ak.to_numpy(va), ak.to_numpy(vb)
            same = (xa == xb) | (np.isnan(xa) & np.isnan(xb) if xa.dtype.kind == "f" else False)
            nd = int((~same).sum())
        else:
            na, nb = ak.num(va), ak.num(vb)
            lens = ak.to_numpy(na == nb)
            fa, fb = ak.to_numpy(ak.flatten(va[lens])), ak.to_numpy(ak.flatten(vb[lens]))
            same = (fa == fb) | (np.isnan(fa) & np.isnan(fb) if fa.dtype.kind == "f" else False)
            ev_bad = ~lens
            if len(fa):
                per = ak.unflatten(~same, ak.to_numpy(na[lens]))
                ev_bad[np.where(lens)[0]] = ak.to_numpy(ak.any(per, axis=1))
            nd = int(ev_bad.sum())
        if nd:
            ndiff_branches += 1
            ndiff_values += nd
            print(f"DIFF {k}: {nd} events")
    print(f"compared {len(ka & kb)} common branches over {len(order)} matched events: "
          f"{ndiff_branches} branches differ, {ndiff_values} differing (branch, event) pairs")
    sys.exit(1 if bad or ndiff_branches else 0)


if __name__ == "__main__":
    main()
