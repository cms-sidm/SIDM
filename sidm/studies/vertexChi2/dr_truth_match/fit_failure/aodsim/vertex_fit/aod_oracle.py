"""Oracle 1: the aod-mode 'full' fit against the DSA-DSA vertices stored in LLPNanoAOD for the same events.
Events are matched by (lumi, event, number of DSA muons, all DSA pt as float32)."""
import sys
import numpy as np
import pandas as pd
import awkward as ak

rundir, nanoidx = sys.argv[1], sys.argv[2]
T = pd.read_parquet(f"{rundir}/aod_tracks.parquet")
P = pd.read_parquet(f"{rundir}/aod_pairs.parquet")
N = ak.from_parquet(nanoidx)

def key_nano():
    d = {}
    pts = N["DSAMuon_pt"]
    for k in range(len(N)):
        kk = (int(N["lumi"][k]), int(N["event"][k]), tuple(np.asarray(pts[k], dtype=np.float32).tolist()))
        d.setdefault(kk, []).append(k)
    return d
dn = key_nano()
g = T.groupby(["part", "ev"])
amap, nmiss, namb = {}, 0, 0
for (part, ev), t in g:
    kk = (int(t["lumi"].iloc[0]), int(t["event"].iloc[0]), tuple(t["pt"].astype(np.float32).tolist()))
    m = dn.get(kk, [])
    if len(m) == 1: amap[(part, ev)] = m[0]
    elif len(m) == 0: nmiss += 1
    else: namb += 1
print(f"AOD events {g.ngroups}: matched uniquely {len(amap)}, no match {nmiss}, ambiguous {namb}")

F = P[P.variant == "full"].copy()
rows = []
for r in F.itertuples():
    k = amap.get((r.part, r.ev))
    if k is None: continue
    i1 = np.asarray(N["DSAMuonVertex_originalMuonIdx1"][k]); i2 = np.asarray(N["DSAMuonVertex_originalMuonIdx2"][k])
    sel = np.where((i1 == r.i) & (i2 == r.j))[0]
    if len(sel) > 1: raise RuntimeError("duplicate stored pair")
    if len(sel):
        s = sel[0]
        rows.append((r.part, r.ev, r.i, r.j, r.stored, 1, r.x, r.y, r.z, r.chi2,
                     float(N["DSAMuonVertex_vx"][k][s]), float(N["DSAMuonVertex_vy"][k][s]), float(N["DSAMuonVertex_vz"][k][s]),
                     float(N["DSAMuonVertex_chi2"][k][s]), r.dca, float(N["DSAMuonVertex_dca"][k][s])))
    else:
        rows.append((r.part, r.ev, r.i, r.j, r.stored, 0, r.x, r.y, r.z, r.chi2, np.nan, np.nan, np.nan, np.nan, r.dca, np.nan))
O = pd.DataFrame(rows, columns=["part", "ev", "i", "j", "emu_stored", "nano_stored", "x", "y", "z", "chi2",
                                "nx", "ny", "nz", "nchi2", "dca", "ndca"])
ct = pd.crosstab(O.emu_stored, O.nano_stored)
print("pairs in matched events:", len(O)); print(ct)
b = O[(O.emu_stored == 1) & (O.nano_stored == 1)]
dpos = np.sqrt((b.x - b.nx) ** 2 + (b.y - b.ny) ** 2 + (b.z - b.nz) ** 2)
rchi = np.abs(b.chi2 - b.nchi2) / np.maximum(np.abs(b.nchi2), 1e-6)
for thr in (1e-4, 1e-3, 1e-2, 1e-1, 1.0):
    print(f"both stored {len(b)}: 3D position within {thr} cm: {(dpos < thr).sum()}")
for thr in (1e-5, 1e-3, 1e-2):
    print(f"  chi2 relative difference < {thr}: {(rchi < thr).sum()}")
print("  dca abs diff < 1e-4 cm:", (np.abs(b.dca - b.ndca) < 1e-4).sum())
O.to_parquet(f"{rundir}/oracle1.parquet")
