#!/usr/bin/env python3
"""Every branch of Events present in two NANO files, on their common events (run, lumi, event).

usage: python3 branch_diff.py <a.root[,more]> <b.root[,more]> [--skip-prefix=P1,P2] [--list]

b may hold many more events than a (a central NANO file): its keys are read first and only the entry range that
holds a's events is read. Per branch: values differing (jagged: differing structure counts the branch as differing).
Printed per collection prefix (text before the first "_", or the branch name): branches in common, equal, unequal,
and the largest relative difference |a - b| / max(|a|, |b|) over the unequal float branches. --list names the
unequal branches. Branches present in one file only are listed per prefix, and a change of type counts as unequal.
The script only prints; its exit code is 0 whatever it finds.
"""
import sys
from collections import defaultdict

import awkward as ak
import numpy as np
import uproot

KEYS = ["run", "luminosityBlock", "event"]


def open_tree(spec):
    return [uproot.open(p)["Events"] for p in spec.split(",")]


def keys_of(trees):
    out = []
    for t in trees:
        k = t.arrays(KEYS, library="np")
        out.append(list(zip(k["run"].tolist(), k["luminosityBlock"].tolist(), k["event"].tolist())))
    return out


def main(sa, sb, skip, listing):
    ta, tb = open_tree(sa), open_tree(sb)
    ka, kb = keys_of(ta), keys_of(tb)
    # b is read only over the entry range of each of its trees that holds a's events
    posb = {}
    for i, ks in enumerate(kb):
        for j, k in enumerate(ks):
            posb[k] = (i, j)
    flat_a = [k for ks in ka for k in ks]
    hit = [posb.get(k) for k in flat_a]
    rng = {}
    for h in hit:
        if h:
            lo, hi = rng.get(h[0], (h[1], h[1]))
            rng[h[0]] = (min(lo, h[1]), max(hi, h[1]))
    offs, o = {}, 0
    for i in sorted(rng):
        offs[i] = o
        o += rng[i][1] - rng[i][0] + 1
    has = np.array([h is not None for h in hit])
    order = np.array([offs[h[0]] + h[1] - rng[h[0]][0] for h in hit if h], dtype=np.int64)
    print(f"events: a {len(flat_a)}, b {sum(map(len, kb))}, common {int(has.sum())}; b entries read {o}")
    na, nb = set(ta[0].keys()), set(tb[0].keys())
    names = sorted(na & nb)
    names = [n for n in names if not any(n.startswith(p) for p in skip) and n not in KEYS]
    pre = lambda n: n.split("_")[0] if "_" in n else n
    only = defaultdict(lambda: [[], []])
    for n in sorted(na - nb):
        only[pre(n)][0].append(n)
    for n in sorted(nb - na):
        only[pre(n)][1].append(n)
    groups = defaultdict(lambda: [0, 0, 0.0, []])
    for n in names:
        try:
            xa = ak.concatenate([t[n].array() for t in ta])[has]
            xb = ak.concatenate([tb[i][n].array(entry_start=rng[i][0], entry_stop=rng[i][1] + 1) for i in sorted(rng)])[order]
        except Exception as e:
            g = groups[n.split("_")[0] if "_" in n else n]
            g[0] += 1; g[1] += 1; g[3].append(n + " (unreadable: %s)" % type(e).__name__)
            continue
        g = groups[n.split("_")[0] if "_" in n else n]
        g[0] += 1
        if str(ak.type(xa).content) != str(ak.type(xb).content):
            g[1] += 1; g[3].append(f"{n} (type {ak.type(xa).content} -> {ak.type(xb).content})")
            continue
        same_struct = True
        if xa.ndim > 1:
            same_struct = bool(ak.all(ak.num(xa) == ak.num(xb)))
        if not same_struct:
            g[1] += 1; g[3].append(n + " (structure)")
            continue
        fa = ak.to_numpy(ak.flatten(xa, axis=None)) if xa.ndim > 1 else ak.to_numpy(xa)
        fb = ak.to_numpy(ak.flatten(xb, axis=None)) if xb.ndim > 1 else ak.to_numpy(xb)
        if fa.dtype.kind == "f":
            d = (fa != fb) & ~(np.isnan(fa) & np.isnan(fb))
        else:
            d = fa != fb
        if d.any():
            g[1] += 1
            g[3].append(f"{n} ({int(d.sum())})")
            if fa.dtype.kind == "f":
                den = np.maximum(np.abs(fa[d]), np.abs(fb[d])).astype(float)
                rel = np.where(den > 0, np.abs(fa[d] - fb[d]) / np.where(den > 0, den, 1), 0)
                g[2] = max(g[2], float(np.nanmax(rel)))
    print("branches in one file only, per prefix:" + ("" if only else " none"))
    for p in sorted(only):
        print(f"  {p}: only in a {len(only[p][0])} {only[p][0][:15]}; only in b {len(only[p][1])} {only[p][1][:15]}")
    tot_c = sum(g[0] for g in groups.values()); tot_u = sum(g[1] for g in groups.values())
    print(f"branches in common {tot_c}: equal {tot_c - tot_u}, unequal {tot_u}")
    print(f"{'prefix':<28s} {'common':>6s} {'equal':>6s} {'unequal':>7s} {'max rel. diff':>13s}")
    for p in sorted(groups):
        c, u, r, lst = groups[p]
        print(f"{p:<28s} {c:6d} {c - u:6d} {u:7d} {r:13.3g}" + (("   " + ", ".join(lst)) if listing and lst else ""))


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    skip = next((x.split("=", 1)[1].split(",") for x in sys.argv[1:] if x.startswith("--skip-prefix=")), [])
    if len(args) != 2:
        sys.exit(__doc__)
    main(args[0], args[1], skip, "--list" in sys.argv)
