"""Interventions on the prior's strength along the flight direction (route B harness, knn10).
The fit carries an isotropic prior (sigma 100 cm) at its start point; scaling all five errors of both tracks of a pair
by f is the same fit as the prior covariance divided by f^2.  A transverse excursion u along a pair of polar angle theta is
a 3D excursion u / sin(theta), so in transverse units the prior acts with weight 1e-4 / sin^2(theta).
  psin : every pair, errors x sth  (prior in transverse units as for sin(theta) = 1)
  pswap: barrel pairs errors x sth / s_e, endcap pairs errors x sth / s_b (s_e, s_b: median sth of endcap, barrel pairs),
         so each region feels the prior as the other region's median pair does; overlap pairs unchanged.
sth = sin of the polar angle of the summed momentum of the two tracks at the TTMD point (m16_all_dd.parquet)."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, hlib as H
d = np.load(H.ME + "out/knn10_P.npz")
t = H.t12().set_index("rowid")
a = pd.read_parquet(H.OV + "rec2mu2e/m16_all_dd.parquet", columns=["rowid", "sth"]).set_index("rowid")
sth = a.sth.reindex(d["tags"]).values
reg = t.region.reindex(d["tags"]).values
print("sth finite", np.isfinite(sth).sum(), "of", len(sth))
sb = np.nanmedian(sth[reg == "barrel"]); se = np.nanmedian(sth[reg == "endcap"])
print("median sth barrel %.4f endcap %.4f overlap %.4f" % (sb, se, np.nanmedian(sth[reg == "overlap"])))
sth = np.where(np.isfinite(sth), sth, 1.0)
facs = {"psin": sth,
        "pswap": np.where(reg == "barrel", sth / se, np.where(reg == "endcap", sth / sb, 1.0))}
for nm, f in facs.items():
    out = []
    for T in (d["A"], d["B"]):
        C = H.cov(T) * (f ** 2)[:, None, None]
        out.append(H.set_cov(T, C))
    H.write_lines(H.ME + f"out/in_{nm}.txt", d["tags"], out[0], out[1], nm)
    print("wrote", nm, "factor quantiles", np.round(np.quantile(f, [0.05, 0.5, 0.95]), 3))
