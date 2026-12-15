#!/usr/bin/env python3
"""Pass fraction of the production trigger filter in one central NanoAOD file per simulation sample (HLT bits only).

usage: python3 pass_fractions_nano.py CHOICE_FILE > results/pass_fractions_mc2024.txt

CHOICE_FILE: lines "<MINIAODSIM dataset> <its NanoAODv15 child dataset>". For each line the first file of the NanoAOD
dataset in DAS (dasgoclient, sorted by name) is read through the FNAL xrootd redirector with ROOT; written: the
MINIAODSIM dataset, the NanoAOD file, its events, the events and the generator-weight fraction that fire one of the
paths of the l2novtx_mu37 filter (make_crab_tasks.py), and the paths missing from the file (counted as not fired).
Run with dasgoclient, a grid proxy and PyROOT (a CMSSW_16_0_10 environment).
"""
import subprocess
import sys

import ROOT

PATHS = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
         "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4", "HLT_Mu37_TkMu27"]
XRD = "root://cmsxrootd.fnal.gov/"

print("# MINIAODSIM_dataset nano_file events passing frac weighted_frac missing_paths")
for line in open(sys.argv[1]):
    mini, nano = line.split()
    files = sorted(subprocess.run(["dasgoclient", f"-query=file dataset={nano}"], capture_output=True, text=True,
                                  check=True).stdout.split())
    f = ROOT.TFile.Open(XRD + files[0])
    t = f.Get("Events")
    have = {b.GetName() for b in t.GetListOfBranches()}
    present = [p for p in PATHS if p in have]
    missing = [p for p in PATHS if p not in have]
    rdf = ROOT.RDataFrame(t)
    sel = " || ".join(present) if present else "false"
    n = rdf.Count()
    w = rdf.Sum("genWeight")
    p = rdf.Filter(sel).Count()
    wp = rdf.Filter(sel).Sum("genWeight")
    n, p, w, wp = n.GetValue(), p.GetValue(), w.GetValue(), wp.GetValue()
    print(f"{mini} {files[0]} {n} {p} {p / n:.4f} {wp / w:.4f} {','.join(missing) or '-'}", flush=True)
    f.Close()
