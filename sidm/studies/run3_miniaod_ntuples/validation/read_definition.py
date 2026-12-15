#!/usr/bin/env python3
"""Print the definition parameters stored in a NANO file of the maker (its ParameterSets tree).

usage (CMSSW environment, ROOT): python3 read_definition.py FILE.root
"""
import re
import sys

import ROOT

KEYS = ("windowScalePt", "definitionTag", "layout", "windowDTx", "windowDTy", "windowCSCx", "windowCSCy", "cscCount",
        "requireHitStation", "writeAux", "writeDiagnosticsV2")
f = ROOT.TFile.Open(sys.argv[1])
found = False
for e in f.Get("ParameterSets"):
    s = str(e.IdToParameterSetsBlobs.second.pset())
    if "@module_type=+Z(MiniAODDSAMuonTableProducer" in s:
        found = True
        for k in KEYS:
            m = re.search(k + r"=[^;>]*", s)
            print(m.group(0).replace("\x00", "") if m else k + " not set")
if not found:
    sys.exit("no MiniAODDSAMuonTableProducer configuration in " + sys.argv[1])
