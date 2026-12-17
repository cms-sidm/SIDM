"""csv-mode input for the AOD pairs: population Q (opposite charge, dR(ref) < 0.4, TTMD <= 15 cm or failed) of the
odd events, with covariance variants fullcsv (exact), diag, tmean, knn1, knn10; the library is the tracks of even events.
usage: python make_pairs_aod.py RUNDIR OUT"""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import corr_model as CM

rundir, out = sys.argv[1:3]
T = pd.read_parquet(f"{rundir}/aod_tracks.parquet")
F = pd.read_parquet(f"{rundir}/aod_pairs_full_annot.parquet")
T["evkey"] = T.part + ":" + T.ev.astype(str)
T["odd"] = (T.ev % 2 == 1)
lib = CM.lib_from_aod(T[~T.odd])
Q = F[F.opp & (F.dr_ref < 0.4) & F.le15 & (F.ev % 2 == 1)]
Ti = T.set_index(["part", "ev", "idx"])
methods = ["diag", "tmean", "knn1", "knn10"]
need = sorted(set(zip(Q.part, Q.ev, Q.i)) | set(zip(Q.part, Q.ev, Q.j)))
tt = Ti.loc[need].reset_index()
X = CM.features(tt.pt.values, tt.eta.values, tt.ptErr.values, tt.etaErr.values, tt.phiErr.values, tt.dxyErr.values,
                tt.dzErr.values, tt.vx.values, tt.vy.values, tt.vz.values, tt.nStations.values, tt.nDT.values, tt.nCSC.values)
s = (np.sign(tt.eta.values) * tt.charge.values).astype(int)
Rm = {m: CM.predict(m, lib, X, s) for m in methods}
pos = {k: n for n, k in enumerate(zip(tt.part, tt.ev, tt.idx))}
Rfull = CM.corr_from_cov_cols(tt)
lines = []
for r in Q.itertuples():
    tag = f"{r.part}:{r.ev}:{r.i}:{r.j}"
    for var in ["fullcsv"] + methods:
        parts = [tag, var]
        for k in (r.i, r.j):
            n = pos[(r.part, r.ev, k)]; t = tt.iloc[n]
            if var == "fullcsv":
                M = np.zeros((5, 5)); kk = 0
                for a in range(5):
                    for b in range(a, 5):
                        M[a, b] = M[b, a] = t[CM.COV_COLS[kk]]; kk += 1
                C = M
            else:
                C = CM.track_cov(t.pt, t.eta, t.charge, t.ptErr, t.etaErr, t.phiErr, t.dxyErr, t.dzErr, Rm[var][n])
            parts += CM.fmt_track(t.charge, t.pt, t.eta, t.phi, t.vx, t.vy, t.vz, t.chi2, t.ndof, C)
        lines.append(" ".join(parts))
open(out, "w").write("\n".join(lines) + "\n")
print("pairs", len(Q), "lines", len(lines), "library tracks", len(lib["R"]))
