#!/usr/bin/env python3
"""Disk replicas of the input datasets in Rucio (read-only: no rule, transfer or recall is requested).

usage: python3 disk_replicas.py [DATASETS_FILE] > results/disk_replicas_2024.txt     (default datasets_2024.txt)

For each dataset (a Rucio container of blocks) and each block, the RSEs whose replica of the block is complete
(available_length == length). Disk = any RSE whose name does not end in "_Tape". Written per dataset: blocks;
"one_disk_rse", a disk RSE that holds every block completely ("-" if none); "every_block_on_disk", whether each block
is complete on some disk RSE (possibly different ones); "fnal_disk", the share of blocks complete at T1_US_FNAL_Disk;
"tape_only_blocks", blocks complete on tape only. Needs the Rucio client (/cvmfs/cms.cern.ch/rucio/setup-py3.sh),
RUCIO_ACCOUNT and a grid proxy.
"""
import os
import sys
from collections import Counter

from rucio.client import Client

path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "datasets_2024.txt")
c = Client()
print("# kind dataset blocks one_disk_rse every_block_on_disk fnal_disk tape_only_blocks")
for line in open(path):
    if line.startswith("#") or not line.strip():
        continue
    kind, ds = line.split()[:2]
    blocks = [d["name"] for d in c.list_content("cms", ds)]
    complete = {b: set() for b in blocks}
    # one call per block: list_dataset_replicas_bulk returned stale records (UNAVAILABLE, length 0) for blocks that
    # this call shows complete (2026-12-13)
    for blk in blocks:
        for r in c.list_dataset_replicas("cms", blk):
            if r["length"] and r["available_length"] == r["length"]:
                complete[blk].add(r["rse"])
    disk = {b: {s for s in rses if not s.endswith("_Tape")} for b, rses in complete.items()}
    counts = Counter(s for rses in disk.values() for s in rses)
    full = sorted(s for s, n in counts.items() if n == len(blocks))
    every = all(disk[b] for b in blocks)
    fnal = sum("T1_US_FNAL_Disk" in disk[b] for b in blocks)
    tape_only = sum(1 for b in blocks if complete[b] and not disk[b])
    none = sum(1 for b in blocks if not complete[b])
    print(f"{kind} {ds} {len(blocks)} {','.join(full) or '-'} {every} {fnal}/{len(blocks)} {tape_only}"
          + (f" (blocks with no complete replica: {none})" if none else ""), flush=True)
