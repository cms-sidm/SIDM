"""Control for the rest of the m_Zd = 1.2 GeV spread between mediator masses that
decay_length_control.py leaves: how much of it does the measured fall of the selected-LJ
efficiency from generated Lxy 10-30 cm to 30-100 cm account for?

Per LJ (LJ_TABLE of mass_point_spread.py: gen Lxy 10-100 cm, gen dR 0.02-0.05), lambda_T =
(pT_A / m_Zd) * ctau as in decay_length_control.py, and the share at 10-20 cm (and 10-30 cm) given
the window for an exponential decay times an efficiency that is flat, or r times lower in 30-100 cm
than in 10-30 cm and flat inside each:
  flat:  P(10-20) = (e10 - e20) / (e10 - e100)
  step:  P(10-20) = (e10 - e20) / ((e10 - e30) + r (e30 - e100)),   e_x = exp(-x / lambda_T)
r is the base_ljDisplacementIso_cosAlpha value of the LJ's own sample, (M, lifetime), from
../../lj_vtx_eff/lj_vtx_eff_lxy_slope.py (R_CSV). r is the selected Lxy distribution over the
generated one in two bins, so the 10-30 cm share is close to closed by construction and is printed
as the check of the decay model; the 10-20 cm share is the test, and what is left there is the
efficiency falling inside 10-30 cm, which two bins cannot describe. LJs of samples without an r
(no dark photon in one of the two bins) are left out and counted. sigma is the binomial error of
the observed share.

usage: python efficiency_step_control.py LJ_TABLE R_CSV > efficiency_step_control.txt
"""
import sys

import numpy as np
import pandas as pd

R = pd.read_csv(sys.argv[2]).set_index(["m_med_GeV", "ctau_mm"]).r
T = pd.read_parquet(sys.argv[1], columns=["mass", "mzd", "ctau", "gen_a_lxy",
                                          "d1_pt", "d1_phi", "d2_pt", "d2_phi"])
T = T[(T.mzd == 1.2) & T.mass.isin(R.index.get_level_values(0))].copy()
T["r"] = [R.get((m, c), np.nan) for m, c in zip(T.mass.astype(float), T.ctau.astype(float))]
miss = T[~np.isfinite(T.r)].groupby(["mass", "ctau"]).size()
print(f"LJs of samples without r, left out: {int(miss.sum())} of {len(T)}"
      + ("".join(f"\n  M {m:g} GeV, ctau {c:g} mm: {n}" for (m, c), n in miss.items()) if len(miss) else ""))
T = T[np.isfinite(T.r)]
px = T.d1_pt * np.cos(T.d1_phi) + T.d2_pt * np.cos(T.d2_phi)
py = T.d1_pt * np.sin(T.d1_phi) + T.d2_pt * np.sin(T.d2_phi)
lam = (np.hypot(px, py) / T.mzd * T.ctau / 10.0).to_numpy()  # cm (ctau in mm)
e10, e20, e30, e100 = (np.exp(-x / lam) for x in (10, 20, 30, 100))
r = T.r.to_numpy()
T["obs_10_20"] = (T.gen_a_lxy < 20).astype(float)
T["flat_10_20"] = (e10 - e20) / (e10 - e100)
T["step_10_20"] = (e10 - e20) / ((e10 - e30) + r * (e30 - e100))
T["obs_10_30"] = (T.gen_a_lxy < 30).astype(float)
T["step_10_30"] = (e10 - e30) / ((e10 - e30) + r * (e30 - e100))
G = T.groupby("mass")[["obs_10_20", "flat_10_20", "step_10_20", "obs_10_30", "step_10_30"]].mean()
G.insert(0, "n_lj", T.groupby("mass").size())
G["sigma_10_20"] = np.sqrt(G.obs_10_20 * (1 - G.obs_10_20) / G.n_lj)
G["obs_minus_flat_10_20"] = G.obs_10_20 - G.flat_10_20
G["obs_minus_step_10_20"] = G.obs_10_20 - G.step_10_20
G["step_share_of_excess"] = 1 - G.obs_minus_step_10_20 / G.obs_minus_flat_10_20
G["obs_minus_step_10_30"] = G.obs_10_30 - G.step_10_30
print("m_Zd = 1.2 GeV, selected LJs at generated Lxy 10-100 cm and generated dR 0.02-0.05, per M (GeV):")
print(G.T.to_string(float_format=lambda x: f"{x:.5f}"))
