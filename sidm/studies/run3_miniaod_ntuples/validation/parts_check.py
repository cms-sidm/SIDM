#!/usr/bin/env python3
"""The parts of a split input against the evaluator's events: every evaluator event in exactly one part, once.

usage: python3 parts_check.py <evaluator.root> <part1.root> [<part2.root> ...]

Exit 1 unless the parts together hold as many events as the evaluator file, the evaluator file holds no event twice,
and the union of the parts is the evaluator's set (so no event repeats inside a part or across parts); also exit 1
when the parts and the evaluator have no event in common. Prints the repeats inside each part and in the evaluator.
"""
import sys
from collections import Counter

import uproot


def keys(f):
    t = uproot.open(f)["Events"]
    return [tuple(x) for x in zip(*[t[b].array(library="np").tolist() for b in ("run", "luminosityBlock", "event")])]


def repeats(k):
    return sorted(x for x, n in Counter(k).items() if n > 1)


if len(sys.argv) < 3:
    sys.exit(__doc__)
ev = keys(sys.argv[1])
parts = [keys(f) for f in sys.argv[2:]]
union, dup = set(), 0
for p in parts:
    dup += len(union & set(p))
    union |= set(p)
fails = []
for f, p in zip(sys.argv[2:], parts):
    r = repeats(p)
    if r:
        fails.append(f"events repeated inside {f}: {len(r)} {r[:20]}")
r = repeats(ev)
if r:
    fails.append(f"events repeated in the evaluator: {len(r)} {r[:20]}")
if dup:
    fails.append(f"events in more than one part: {dup}")
total = sum(len(p) for p in parts)
if not (total == len(ev) == len(set(ev))):
    fails.append(f"sum of the parts {total}, evaluator {len(ev)}, evaluator distinct {len(set(ev))}: not all equal")
if union != set(ev):
    fails.append(f"union of the parts differs from the evaluator set: {len(union - set(ev))} only in the parts,"
                 f" {len(set(ev) - union)} only in the evaluator")
if not union & set(ev):
    fails.append("no event in common between the parts and the evaluator: nothing compared")
print(f"parts {[len(p) for p in parts]} sum {total}; distinct in the union {len(union)}; evaluator {len(ev)}"
      f" (distinct {len(set(ev))})")
print("RESULT: " + ("PASS" if not fails else "FAIL: " + " | ".join(fails)))
sys.exit(1 if fails else 0)
