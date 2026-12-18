"""2024-only numbers from the detector maps of era_fingerprint_v2.npz (second production, 200 GeV / 1.2 GeV /
4.8 mm, both channels, 120 chunks each). Reproduces the fixed-rectangle values of era_fingerprint_regions_v2.json
(bp_fixed_2024_A/B, bp_exclusive rectangle) as a check, then reads reference regions in the same 2024 map."""
import sys, json
import numpy as np
H = np.load(sys.argv[1], allow_pickle=True)
EE_ETA = np.round(np.arange(-3.0, 3.0001, 0.1), 2)
BP_ETA = np.round(np.arange(-2.4, 2.4001, 0.1), 2)
PHI = np.linspace(-np.pi, np.pi, 37)
deg = np.degrees(PHI)

def mask(etas, e0, e1, phis):
    ie = (etas[:-1] >= e0 - 1e-9) & (etas[1:] <= e1 + 1e-9)
    ip = np.zeros(len(PHI) - 1, dtype=bool)
    for p0, p1 in phis:
        ip |= (deg[:-1] >= p0 - 1e-6) & (deg[1:] <= p1 + 1e-6)
    return np.outer(ie, ip)

def bp(m, e="2024"):
    n = H[f"bp_ntrk_{e}"][m].sum(); s1 = H[f"bp_lay_{e}"][m].sum()
    mean = s1 / n; var = H[f"bp_lay2_{e}"][m].sum() / n - mean ** 2
    k, d = H[f"bp_pf_{e}"][m].sum(), H[f"bp_den_{e}"][m].sum()
    return dict(layers=round(float(mean), 3), layers_err=round(float(np.sqrt(var / n)), 3), n_mu=int(n),
                pf=round(float(k / d), 4), pf_err=round(float(np.sqrt(k / d * (1 - k / d) / d)), 4), pf_den=int(d))

out = {}
A = mask(BP_ETA, -2.4, -1.4, [(120, 180)])
B = mask(BP_ETA, 1.4, 1.8, [(160, 180), (-180, -140)])
S = mask(BP_ETA, -1.6, 0.0, [(-70, -50)])   # -1.2217 to -0.8727 rad
out["A"] = bp(A); out["B"] = bp(B); out["sector"] = bp(S)
# references in the same 2024 map: same eta band, the other phi
out["A_ref_same_eta_other_phi"] = bp(mask(BP_ETA, -2.4, -1.4, [(-180, 180)]) & ~A)
out["B_ref_same_eta_other_phi"] = bp(mask(BP_ETA, 1.4, 1.8, [(-180, 180)]) & ~B)
# references by mirror: A at positive eta, B at negative eta (same phi)
out["A_ref_mirror_eta"] = bp(mask(BP_ETA, 1.4, 2.4, [(120, 180)]))
out["B_ref_mirror_eta"] = bp(mask(BP_ETA, -1.8, -1.4, [(160, 180), (-180, -140)]))
out["sector_ref_same_eta_other_phi"] = bp(mask(BP_ETA, -1.6, 0.0, [(-180, 180)]) & ~S)
out["all_bins"] = bp(np.ones_like(A))
# ECAL endcap map, efficiency per dark photon
num, den = H["ee_dp_num_2024"], H["ee_dp_den_2024"]
endcap = np.outer(np.abs((EE_ETA[:-1] + EE_ETA[1:]) / 2) > 1.5, np.ones(36, bool))
k, d = num[endcap].sum(), den[endcap].sum()
out["ee_endcaps"] = dict(eff=round(float(k / d), 4), err=round(float(np.sqrt(k / d * (1 - k / d) / d)), 4), n=int(d))
for sgn, lab in ((1, "pos"), (-1, "neg")):
    m = endcap & np.outer(sgn * (EE_ETA[:-1] + EE_ETA[1:]) > 0, np.ones(36, bool))
    k, d = num[m].sum(), den[m].sum()
    out[f"ee_{lab}"] = dict(eff=round(float(k / d), 4), err=round(float(np.sqrt(k / d * (1 - k / d) / d)), 4), n=int(d))
# per-bin: deviation from the endcap average in binomial standard deviations
p0 = out["ee_endcaps"]["eff"]
with np.errstate(invalid="ignore", divide="ignore"):
    eff = num / den; z = (eff - p0) / np.sqrt(p0 * (1 - p0) / den)
sel = endcap & (den >= 10)
out["ee_bins"] = dict(n_bins_den_ge_10=int(sel.sum()), min_eff=round(float(np.nanmin(eff[sel])), 3),
                      n_below_0p8=int((eff[sel] < 0.8).sum()), n_below_0p5=int((eff[sel] < 0.5).sum()),
                      n_z_below_m3=int((z[sel] < -3).sum()), min_z=round(float(np.nanmin(z[sel])), 2),
                      expected_z_below_m3=round(float(sel.sum() * 0.00135), 2))
ib = np.argwhere(sel & (z == np.nanmin(z[sel])))[0]
out["ee_bins"]["min_z_bin"] = dict(eta=[float(EE_ETA[ib[0]]), float(EE_ETA[ib[0] + 1])],
                                   phi=[round(float(PHI[ib[1]]), 3), round(float(PHI[ib[1] + 1]), 3)],
                                   num=int(num[tuple(ib)]), den=int(den[tuple(ib)]))
print(json.dumps(out, indent=1))
