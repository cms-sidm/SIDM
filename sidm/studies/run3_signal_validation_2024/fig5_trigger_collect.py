"""Trigger efficiency of the 2024 signal grid (SIDMNano ntuples made from MiniAOD), per grid point: the four paths
of the analysis's `pass triggers` cut (sidm/definitions/cuts.py) and their OR.

Two denominators per point:
- all generated events;
- events passing the 2018 generator filter, emulated on GenPart (>= 4 prompt final-state e/mu with pT > 4 GeV,
  |eta| < 2.4, production vertex rho < 740 cm and |z| < 960 cm; the same emulation as gen_requirement.py of the
  run3_signal_validation study: status 1 with the statusFlags bits isPrompt (0), fromHardProcess (8) and
  isLastCopy (13)). The 2018 samples were produced with that filter; the 2024 samples without it.

Reads only the HLT bits and the GenPart columns of the filter, one file per task, in parallel. Writes one JSON
list with a record per grid point (raw counts; efficiencies are made by the drawing script).

Usage (LPC, notebook venv, valid VOMS proxy):
    python -I fig5_trigger_collect.py <out.json> [processes, default 16]
"""
import json
import os
import re
import subprocess
import sys
import time
from collections import defaultdict
from multiprocessing import Pool

import awkward as ak
import numpy as np
import uproot

BASE = "/store/user/murtazas/SIDM/run3_signal_miniaod/2024"
REDIRECTOR = "root://cmseos.fnal.gov/"
PATHS = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
         "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]
GEN = ["GenPart_pdgId", "GenPart_status", "GenPart_statusFlags", "GenPart_pt", "GenPart_eta",
       "GenPart_vx", "GenPart_vy", "GenPart_vz"]
NAME = re.compile(r"SIDM_BsTo2DpTo(?P<chan>4Mu|2Mu2E)_MBs-(?P<mbs>\d+)_MDp-(?P<mdp>[\dp]+)_ctau-(?P<ctau>[\dp]+)$")


def gen_filter_2018(a):
    pid, fl = abs(a["GenPart_pdgId"]), a["GenPart_statusFlags"]
    lep = (((pid == 11) | (pid == 13)) & (a["GenPart_status"] == 1) & ((fl & 1) > 0)
           & ((fl & (1 << 8)) > 0) & ((fl & (1 << 13)) > 0))
    sel = lep & (a["GenPart_pt"] > 4.0) & (abs(a["GenPart_eta"]) < 2.4) \
        & (np.hypot(a["GenPart_vx"], a["GenPart_vy"]) < 740.0) & (abs(a["GenPart_vz"]) < 960.0)
    return ak.to_numpy(ak.sum(sel, axis=1) >= 4)


def list_files():
    out = subprocess.run(["eos", REDIRECTOR, "find", "-f", BASE], capture_output=True, text=True, check=True).stdout
    files = defaultdict(list)
    for line in out.split():
        if not line.endswith("_SIDMNANO.root"):
            continue
        sample = line.split("/")[-2]
        files[sample].append(REDIRECTOR + "/" + line.replace("/eos/uscms", "", 1))
    return files


def read_one(task):
    sample, url = task
    for attempt in range(3):
        try:
            a = uproot.open(url)["Events"].arrays(PATHS + GEN)
            break
        except Exception as err:  # transient xrootd errors: retry, then report
            if attempt == 2:
                return sample, url, None, repr(err)
            time.sleep(5)
    filt = gen_filter_2018(a)
    hlt = {p: ak.to_numpy(a[p]).astype(bool) for p in PATHS}
    orr = np.logical_or.reduce([hlt[p] for p in PATHS])
    c = dict(n=len(filt), n_filt=int(filt.sum()), k_or=int(orr.sum()), k_or_filt=int((orr & filt).sum()))
    for p in PATHS:
        c[f"k_{p}"] = int(hlt[p].sum())
        c[f"k_{p}_filt"] = int((hlt[p] & filt).sum())
    return sample, url, c, None


def main():
    out, nproc = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 16
    files = list_files()
    tasks = [(s, u) for s in sorted(files) for u in sorted(files[s])]
    print(f"{len(files)} samples, {len(tasks)} files", flush=True)
    tot = defaultdict(lambda: defaultdict(int))
    nfiles, failed = defaultdict(int), []
    t0 = time.time()
    with Pool(nproc) as pool:
        for i, (sample, url, c, err) in enumerate(pool.imap_unordered(read_one, tasks, chunksize=4)):
            if err:
                failed.append((url, err))
                continue
            nfiles[sample] += 1
            for k, v in c.items():
                tot[sample][k] += v
            if (i + 1) % 200 == 0:
                print(f"{i + 1}/{len(tasks)} files, {time.time() - t0:.0f} s", flush=True)
    rows = []
    for sample in sorted(tot):
        m = NAME.match(sample)
        if not m:
            raise RuntimeError(f"unexpected sample name {sample}")
        rows.append(dict(sample=sample, chan=m["chan"], mbs=int(m["mbs"]), mdp=float(m["mdp"].replace("p", ".")),
                         ctau_mm=float(m["ctau"].replace("p", ".")), n_files=nfiles[sample],
                         n_files_listed=len(files[sample]), **tot[sample]))
    meta = dict(paths=PATHS, base=BASE, files_read=sum(nfiles.values()), files_failed=failed,
                filter="2018 generator filter emulated on GenPart (see module docstring)",
                producer=os.path.basename(__file__))
    with open(out, "w") as f:
        json.dump(dict(meta=meta, points=rows), f, indent=1)
    print(f"wrote {out}: {len(rows)} points, {meta['files_read']} files read, {len(failed)} failed, "
          f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
