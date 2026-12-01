"""Do the two transverse circles cross? (ClosestApproachInRPhi case f1 of lj_distance._cair, field at the first
track's reference point.) f_inv against the crossing flag, by region and angle. AOD sample, production fit."""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# lj_distance.py of dr_truth_match/
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
import lj_distance as L

def circles(A, B):
    bz = L.bz_parabolic(A["x"], A["y"], A["z"]) * L.C_GEV
    xa, ya, ra = L._circle(A, bz); xb, yb, rb = L._circle(B, bz)
    d = np.hypot(xb - xa, yb - ya)
    cross = (d <= ra + rb) & (d >= np.abs(rb - ra))
    # signed margin: how far the circles are from touching (negative = cross), in cm
    margin = np.where(d > np.maximum(ra, rb), d - (ra + rb), np.abs(rb - ra) - d)
    return cross, margin

if __name__ == "__main__":
    rd = sys.argv[1]
    Q = pd.read_parquet(f"{rd}/Q_mech.parquet").reset_index()
    T = pd.read_parquet(f"{rd}/aod_tracks.parquet").set_index(["part", "ev", "idx"])
    t1 = T.loc[list(zip(Q.part, Q.ev, Q.i))].reset_index(drop=True)
    t2 = T.loc[list(zip(Q.part, Q.ev, Q.j))].reset_index(drop=True)
    st = lambda t: dict(x=t.vx.values, y=t.vy.values, z=t.vz.values, px=(t.pt*np.cos(t.phi)).values,
                        py=(t.pt*np.sin(t.phi)).values, pz=(t.pt*np.sinh(t.eta)).values, q=t.charge.values.astype(float))
    c, mg = circles(st(t1), st(t2))
    Q["cross"] = c; Q["margin"] = mg
    Q["ab"] = pd.cut(Q.ang, [0, 1e-3, 3e-3, 0.01, 0.03, 0.1, 10], right=False)
    g = Q[Q.region.isin(["barrel", "endcap"])].groupby(["region", "ab", "cross"], observed=True).agg(
        n=("inv_prod", "size"), f_inv=("inv_prod", "mean"), never100=("never", "mean")).round(3)
    print(g.to_string())
    print("overall: cross", Q.cross.mean().round(3), "f_inv cross", Q[Q.cross].inv_prod.mean().round(3),
          "no cross", Q[~Q.cross].inv_prod.mean().round(3))
    Q[["part", "ev", "i", "j", "cross", "margin"]].to_parquet(f"{rd}/Q_cross.parquet")
