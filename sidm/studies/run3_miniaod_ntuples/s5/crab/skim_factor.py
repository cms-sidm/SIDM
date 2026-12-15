#!/usr/bin/env python3
"""Skim factor of a simulation sample made with a trigger filter (make_nano_job.py --hlt-paths).

usage: python3 skim_factor.py FILE.root [FILE.root ...]     (all files of one sample; root:// URLs work)

The filtered jobs keep the generator-weight table on a path of its own, so the Runs tree counts every event read. The
skim factor is the genWeight sum of the written events over the genEventSumw of the Runs tree, summed over the files:
the value of `skim_factor` in the sample's entry of sidm/configs/ntuples/, which the processor divides the genWeight sum
of the events it reads by (scaled_sum_weights in sidm/tools/sidm_processor.py). Pass exactly the files the processor
reads: a file left out here but read there, or the reverse, makes the normalization wrong. An output with no written
event (no Events branches) still counts its Runs sums. Needs uproot and numpy.
"""
import sys

import uproot

written, total, nread, nwritten = 0.0, 0.0, 0, 0
for path in sys.argv[1:]:
    with uproot.open(path) as f:
        events = f["Events"]
        nwritten += events.num_entries
        if events.num_entries:
            written += float(events["genWeight"].array(library="np").sum())
        r = f["Runs"].arrays(["genEventSumw", "genEventCount"], library="np")
        total += float(r["genEventSumw"].sum())
        nread += int(r["genEventCount"].sum())
print(f"files {len(sys.argv) - 1}; events read {nread}, written {nwritten}; genWeight sum written {written:.6g}, "
      f"genEventSumw {total:.6g}; skim_factor {written / total!r}")
