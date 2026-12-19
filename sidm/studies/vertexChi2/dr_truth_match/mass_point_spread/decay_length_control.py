"""Control for the decay-length mechanism of the m_Zd = 1.2 GeV spread between mediator masses at
10-100 cm (mass_point_spread.py).

Claim to test: at fixed generated dR the selected dark photons have about the same momentum at every M,
the grid's ctau falls with M, so their mean transverse decay length lambda_T = (pT_A / m_Zd) * ctau is
shorter at large M and more of them sit at the start of the 10-100 cm window.

Per LJ (LJ_TABLE of mass_point_spread.py, the nine points, gen Lxy 10-100 cm, gen dR 0.02-0.05): dark-photon pT and p from
the two generated daughters (massless), lambda_T, and the exponential prediction of the share at
10-20 cm given the window, P = (e^-10/l - e^-20/l) / (e^-10/l - e^-100/l), averaged over LJs.

usage: python decay_length_control.py LJ_TABLE
"""
import sys

import numpy as np
import pandas as pd

T = pd.read_parquet(sys.argv[1], columns=["sample", "point", "mass", "mzd", "ctau", "gen_a_lxy",
                                                     "gen_dr_ref", "gdr", "d1_pt", "d1_eta", "d1_phi",
                                                     "d2_pt", "d2_eta", "d2_phi"])
print("daughters are the matched dark photon's children (|gdr - gen_dr_ref| < 1e-3):",
      f"{np.mean(np.abs(T.gdr - T.gen_dr_ref) < 1e-3):.4f}")
px = T.d1_pt * np.cos(T.d1_phi) + T.d2_pt * np.cos(T.d2_phi)
py = T.d1_pt * np.sin(T.d1_phi) + T.d2_pt * np.sin(T.d2_phi)
pz = T.d1_pt * np.sinh(T.d1_eta) + T.d2_pt * np.sinh(T.d2_eta)
T["ptA"] = np.hypot(px, py)
T["pA"] = np.sqrt(px ** 2 + py ** 2 + pz ** 2)
T["lam"] = T.ptA / T.mzd * T.ctau / 10.0  # cm (ctau in mm)
lam = T.lam.to_numpy()
with np.errstate(over="ignore", invalid="ignore"):
    e10, e20, e100 = np.exp(-10 / lam), np.exp(-20 / lam), np.exp(-100 / lam)
    T["p_near"] = np.where(e10 - e100 > 0, (e10 - e20) / (e10 - e100), 1.0)
T["near"] = (T.gen_a_lxy < 20).astype(float)

PTS = ["100/1.2", "150/1.2", "200/1.2", "500/1.2", "800/1.2", "1000/1.2", "500/5", "800/5", "1000/5"]
q = lambda x, a: x.quantile(a)  # noqa: E731
G = T.groupby("point").agg(n=("near", "size"), share_10_20=("near", "mean"), predicted=("p_near", "mean"),
                           ptA_p10=("ptA", lambda x: q(x, .1)), ptA_med=("ptA", "median"),
                           ptA_p90=("ptA", lambda x: q(x, .9)), pA_med=("pA", "median"),
                           lamT_med_cm=("lam", "median")).reindex(PTS)
print("\nper point (selected LJs in the window):\n" + G.round(3).to_string())
T["soft"] = np.minimum(T.d1_pt, T.d2_pt)
T["soft_share"] = T.soft / (T.d1_pt + T.d2_pt)
U = T.groupby("point").agg(soft_p10=("soft", lambda x: q(x, .1)), soft_med=("soft", "median"),
                           soft_p90=("soft", lambda x: q(x, .9)),
                           soft_share_med=("soft_share", "median")).reindex(PTS)
print("\nsofter generated muon per point: pT (GeV) and its share of the two muons' pT sum:\n"
      + U.round(3).to_string())
S = T.groupby(["point", "ctau"]).agg(n=("near", "size"), share_10_20=("near", "mean"), predicted=("p_near", "mean"),
                                     ptA_med=("ptA", "median"), lamT_med_cm=("lam", "median"))
S["share_of_point"] = S.n / S.groupby(level=0).n.transform("sum")
print("\nper sample, m_Zd 1.2 at M >= 200 (both final states pooled):\n"
      + S.loc[["200/1.2", "500/1.2", "800/1.2", "1000/1.2"]].round(3).to_string())
