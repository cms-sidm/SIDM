"""Route A: harness input lines for population Q of the AOD sample (4Mu, 500 GeV, 1.2 GeV, 19 mm; real covariances):
opposite charge, dR(ref) < 0.4, TTMD <= 15 cm or failed. Variants: aod_base (unchanged), aod_psin (all errors x sth),
aod_pswap (barrel x sth/s_e, endcap x sth/s_b), aod_a0p1 (all errors x 0.1). Crossing flag as cross_test.circles."""
import sys; sys.dont_write_bytecode = True
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # cross_test.py
sys.path.insert(2, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))  # lj_distance.py
import numpy as np, pandas as pd, hlib as H
import lj_distance as L
from cross_test import circles
F = pd.read_parquet(H.OV + "aod_run/aod_pairs_full_annot.parquet")
T = pd.read_parquet(H.OV + "aod_run/aod_tracks.parquet").set_index(["part", "ev", "idx"])
Q = F[F.opp & (F.dr_ref < 0.4) & F.le15].reset_index(drop=True)
print("Q", len(Q), "invalid", int((Q.valid == 0).sum()))
t1 = T.loc[list(zip(Q.part, Q.ev, Q.i))].reset_index(drop=True)
t2 = T.loc[list(zip(Q.part, Q.ev, Q.j))].reset_index(drop=True)
st = lambda t: dict(x=t.vx.values, y=t.vy.values, z=t.vz.values, px=(t.pt*np.cos(t.phi)).values,
                    py=(t.pt*np.sin(t.phi)).values, pz=(t.pt*np.sinh(t.eta)).values, q=t.charge.values.astype(float))
c, mg = circles(st(t1), st(t2))
Q["cross"] = c; Q["margin"] = mg
px = (t1.pt*np.cos(t1.phi) + t2.pt*np.cos(t2.phi)).values; py = (t1.pt*np.sin(t1.phi) + t2.pt*np.sin(t2.phi)).values
pz = (t1.pt*np.sinh(t1.eta) + t2.pt*np.sinh(t2.eta)).values
Q["sth"] = np.hypot(px, py) / np.sqrt(px**2 + py**2 + pz**2)
Q["tag"] = np.arange(len(Q))
Q["abi"] = pd.cut(Q.ang, L.ANG_EDGES, right=False, labels=False)
def lines(t):
    cols = ["charge", "pt", "eta", "phi", "vx", "vy", "vz", "chi2", "ndof"] + H.cov.__doc__.split() if False else None
    a = np.column_stack([t.charge, t.pt, t.eta, t.phi, t.vx, t.vy, t.vz, t.chi2, t.ndof] +
                        [t[f"c{a}{b}"] for a, b in H.IDX]).astype(float)
    return a
A, B = lines(t1), lines(t2)
reg = Q.region.values; sth = Q.sth.values
sb = np.median(sth[reg == "barrel"]); se = np.median(sth[reg == "endcap"])
print("median sth barrel %.4f endcap %.4f; regions" % (sb, se), Q.region.value_counts().to_dict())
facs = {"aod_base": np.ones(len(Q)), "aod_psin": sth, "aod_a0p1": np.full(len(Q), 0.1),
        "aod_pswap": np.where(reg == "barrel", sth / se, np.where(reg == "endcap", sth / sb, 1.0))}
for nm, f in facs.items():
    out = [H.set_cov(X, H.cov(X) * (f ** 2)[:, None, None]) for X in (A, B)]
    H.write_lines(H.ME + f"out/in_{nm}.txt", Q.tag.values, out[0], out[1], nm)
Q.drop(columns=["steps"]).to_parquet(H.ME + "out/aod_Q.parquet")
print("wrote", list(facs))
