#!/usr/bin/env python3
"""Content of ntuples: every branch of the Events tree with its type and doc string, and in which files it is.

usage: python3 content.py LABEL=FILE [LABEL=FILE ...]      (root:// URLs work; needs uproot)

Prints, per file, the trees and the number of events; then one line per collection (branches per file); then one
line per branch: name, type, the labels of the files that have it, doc string. The trigger bits (`HLT_`, `L1_`,
`DST_`) are counted per process suffix instead of listed, since the list follows the trigger menu; the `Flag_` bits
are listed.
"""
import collections
import sys

import uproot

BITS = ("HLT_", "L1_", "DST_")


def collection(name):
    if name.startswith("n") and name[1:2].isupper():
        return name[1:]
    return name.split("_")[0]


def suffix(name):
    head, sep, tail = name.rpartition("_p")
    return tail if sep and tail.isupper() and tail.isalpha() else "-"


files = [a.split("=", 1) for a in sys.argv[1:]]
labels = [label for label, _ in files]
branches = {}
for label, path in files:
    with uproot.open(path) as f:
        events = f["Events"]
        branches[label] = {b.name: (b.typename, b.title or "") for b in events.branches}
        print(f"{label}: {path}")
        print(f"  trees {f.keys(cycle=False)}; {events.num_entries} events; {len(branches[label])} branches")

names = sorted(set().union(*(b.keys() for b in branches.values())))
by_coll = collections.defaultdict(list)
for n in names:
    by_coll[collection(n)].append(n)

print("\ncollection: branches per file (" + ", ".join(labels) + ")")
for c, ns in sorted(by_coll.items()):
    counts = [sum(n in branches[label] for n in ns) for label in labels]
    print(f"  {c}: " + " ".join(str(x) for x in counts))

print("\nbranches (name | type | in | doc)")
for c, ns in sorted(by_coll.items()):
    if c + "_" in BITS:
        for label in labels:
            s = collections.Counter(suffix(n) for n in ns if n in branches[label])
            if s:
                print(f"{c}_* in {label}: " + ", ".join(f"{k if k != '-' else 'no suffix'} {v}" for k, v in sorted(s.items())))
        continue
    for n in ns:
        have = [label for label in labels if n in branches[label]]
        typ, doc = branches[have[0]][n]
        print(f"{n} | {typ} | {','.join(have)} | {doc if doc != n else ''}")
