#!/usr/bin/env python3
"""Every branch of the Events tree of two NANO files equal, events joined on run, lumi, event.

usage: python3 regression.py <reference_nano.root> <new_nano.root>

Exit 1 if a branch is present on one side only, an event is present in one file only, a key is repeated in either
file, a branch changed its type, a common branch differs in any value (NaN equals NaN), or the files have no event in
common (nothing compared). Prints what failed; events present in one file only are listed (at most 20 of each).
"""
import sys

import awkward as ak
import numpy as np
import uproot

KEYS = ("run", "luminosityBlock", "event")


def main(ref, new):
    a, b = uproot.open(ref)["Events"], uproot.open(new)["Events"]
    ka_names, kb_names = set(a.keys()), set(b.keys())
    key = lambda t: list(zip(*[t[k].array(library="np").tolist() for k in KEYS]))
    ka, kb = key(a), key(b)
    fails = []
    rep_a, rep_b = len(ka) - len(set(ka)), len(kb) - len(set(kb))
    if rep_a or rep_b:
        fails.append(f"repeated keys: reference {rep_a}, new {rep_b}")
    only_a, only_b = sorted(set(ka) - set(kb)), sorted(set(kb) - set(ka))
    if only_a or only_b:
        fails.append(f"events only in the reference {len(only_a)} {only_a[:20]}, only in the new file {len(only_b)} {only_b[:20]}")
    if ka_names - kb_names or kb_names - ka_names:
        fails.append(f"branches only in the reference {sorted(ka_names - kb_names)}, only in the new file {sorted(kb_names - ka_names)}")
    pos = {}
    for i, k in enumerate(kb):
        pos.setdefault(k, i)
    common = [i for i, k in enumerate(ka) if k in pos]
    ia = np.array(common, dtype=np.int64)
    ib = np.array([pos[ka[i]] for i in common], dtype=np.int64)
    bad = []
    for n in sorted(ka_names & kb_names):
        x, y = a[n].array()[ia], b[n].array()[ib]
        tx, ty = str(ak.type(x).content), str(ak.type(y).content)
        if tx != ty:
            bad.append((n, f"type {tx} -> {ty}"))
            continue
        if x.ndim > 1 and not ak.all(ak.num(x) == ak.num(y)):
            bad.append((n, "structure"))
            continue
        fx = ak.to_numpy(ak.flatten(x, axis=None)) if x.ndim > 1 else ak.to_numpy(x)
        fy = ak.to_numpy(ak.flatten(y, axis=None)) if y.ndim > 1 else ak.to_numpy(y)
        d = (fx != fy) & ~(np.isnan(fx) & np.isnan(fy)) if fx.dtype.kind == "f" else fx != fy
        if d.any():
            bad.append((n, int(d.sum()), float(np.max(np.abs(fx[d] - fy[d]))) if fx.dtype.kind == "f" else None))
    if bad:
        fails.append(f"differing branches {bad}")
    if not common:
        fails.append("no event in common: nothing compared")
    print(f"{len(ka_names & kb_names)} common branches, {len(common)} common events (reference {len(ka)}, new {len(kb)})")
    print("RESULT: " + ("PASS" if not fails else "FAIL: " + " | ".join(fails)))
    return 1 if fails else 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
