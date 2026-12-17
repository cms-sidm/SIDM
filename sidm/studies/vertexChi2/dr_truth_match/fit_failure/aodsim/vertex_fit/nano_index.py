"""Index the DSA muons and stored DSA-DSA vertices of LLPNanoAOD files (read-only xrootd) into a parquet file.
usage: python nano_index.py <file-list> <out.parquet>"""
import sys
import numpy as np
import uproot
import awkward as ak

files = [l.strip() for l in open(sys.argv[1]) if l.strip()]
mu = ["DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "DSAMuon_charge"]
vt = ["DSAMuonVertex_vx", "DSAMuonVertex_vy", "DSAMuonVertex_vz", "DSAMuonVertex_chi2", "DSAMuonVertex_ndof",
      "DSAMuonVertex_originalMuonIdx1", "DSAMuonVertex_originalMuonIdx2", "DSAMuonVertex_dca",
      "DSAMuonVertex_dcaStatus", "DSAMuonVertex_isValid", "DSAMuonVertex_isDSAMuon1", "DSAMuonVertex_isDSAMuon2"]
rows = []
for k, f in enumerate(files):
    t = uproot.open(f)["Events"]
    a = t.arrays(["run", "luminosityBlock", "event"] + mu + vt)
    rec = {"file": np.full(len(a), k), "entry": np.arange(len(a)), "run": a["run"], "lumi": a["luminosityBlock"],
           "event": a["event"]}
    for b in mu + vt:
        rec[b] = a[b]
    rows.append(ak.zip(rec, depth_limit=1))
out = ak.concatenate(rows)
ak.to_parquet(out, sys.argv[2])
print("events", len(out), "files", len(files))
