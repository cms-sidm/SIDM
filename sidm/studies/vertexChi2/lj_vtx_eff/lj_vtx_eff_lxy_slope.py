"""Fall of the LJ efficiency from generated Lxy 10-30 cm to 30-100 cm, against the mediator mass, for
one m_Zd and one generated-dR bin. The defaults, m_Zd = 1.2 GeV and dR in [0.02, 0.05), are the
population of the no-vertex spread between mass points (../dr_truth_match/mass_point_spread/).

eps = dark photons to muons with a mu-type LJ with >= 2 muons within dR < 0.4 in a selection,
over all dark photons to muons in baseNoLj_noTrigger, per generated cell of the same sample. In
baseNoLj_noTrigger and baseNoLj the numerator is n_lj, the matched mu-type LJs with >= 2 muons;
in base_ljDisplacementIso_cosAlpha it is n_genA_matched, the matched dark photons, since its LJ
cuts already require >= 2 muons (n_lj and n_genA_matched agree in every cell used here). The
events of a selection are a subset of all events, so eps is an efficiency with a binomial error
(the counts are unweighted). r = eps[30, 100) / eps[10, 30), the two booked Lxy bins of the
10-100 cm window. Both daughters within |eta| < 2.4.

Prints, per mediator mass M:
- eps and r for baseNoLj_noTrigger (LJ reconstruction), baseNoLj (trigger and event cuts) and
  base_ljDisplacementIso_cosAlpha (trigger, event cuts and LJ cuts, no two-LJ requirement),
  final states summed and separately. Each is against all dark photons, but the three are not
  successive stages: base_ljDisplacementIso_cosAlpha, as vtxLxyDr_signal_2018 ran it, has no
  "DT + CSC hits > 3" on PF muons, so its events are not a subset of baseNoLj's;
- r per softer-muon pT bin, and r standardised to a common softer-muon pT mix;
- eps and r per lifetime sample, in baseNoLj_noTrigger and in base_ljDisplacementIso_cosAlpha.
chi2 values are against one common r over M >= 200 GeV. The binomial errors treat the two dark
photons of a 4Mu event as independent, although they share the event's trigger and selection.
Writes the base_ljDisplacementIso_cosAlpha r per (M, lifetime) to R_CSV, which
../dr_truth_match/mass_point_spread/efficiency_step_control.py reads: inside a 20 cm bin the
decays of a long lifetime sit further out, so r depends on the lifetime as well as on M.

usage: python lj_vtx_eff_lxy_slope.py COUNTS_CSV R_CSV [m_Zd] [dR bin]
  e.g. python lj_vtx_eff_lxy_slope.py counts.csv.gz lxy_slope_r.csv > lxy_slope.txt
"""
import sys

import numpy as np
import pandas as pd

COUNTS, R_CSV = sys.argv[1:3]
MZD = float(sys.argv[3]) if len(sys.argv) > 3 else 1.2
DR = sys.argv[4] if len(sys.argv) > 4 else "[0.02, 0.05)"
NEAR, FAR = "[10, 30)", "[30, 100)"
SELS = {"baseNoLj_noTrigger": "LJ reconstruction", "baseNoLj": "trigger and event cuts",
        "base_ljDisplacementIso_cosAlpha": "trigger, event cuts and LJ cuts"}
FULL = "base_ljDisplacementIso_cosAlpha"
# numerator per selection: LJs with >= 2 muons; FULL's LJ cuts already require them, and its
# matched dark photons are kept as the numerator there
NUM = {"baseNoLj_noTrigger": "n_lj", "baseNoLj": "n_lj", FULL: "n_genA_matched"}

T = pd.read_csv(COUNTS, dtype={"in_acc": str}, keep_default_na=False)
T = T[(T.m_Zd_GeV == MZD) & (T.gen_dr_bin == DR) & (T.in_acc == "1") & T.lxy_bin.isin([NEAR, FAR])].copy()
T["n_lj"] = T[["n_lj_other", "n_lj_no_vertex", "n_lj_pass", "n_lj_chi2_ge5"]].sum(axis=1)
ALL = T[T.selection == "baseNoLj_noTrigger"]
MS = sorted(T.m_med_GeV.unique())
MS_CHI2 = [m for m in MS if m >= 200]


def slope(sel, keys, t=None, a=None):
    """eps per Lxy bin and r per group of keys, for selection sel."""
    t = T if t is None else t
    a = ALL if a is None else a
    den = a.groupby(keys + ["lxy_bin"]).n_genA.sum()
    num = t[t.selection == sel].groupby(keys + ["lxy_bin"])[NUM[sel]].sum()
    num = num.reindex(den.index, fill_value=0)
    eps, n = (num / den).unstack("lxy_bin"), den.unstack("lxy_bin")
    var = eps * (1 - eps) / n
    out = pd.DataFrame({"n_10_30": n[NEAR], "n_30_100": n[FAR], "eps_10_30": eps[NEAR],
                        "eps_30_100": eps[FAR]})
    out["r"] = out.eps_30_100 / out.eps_10_30
    out["r_err"] = out.r * np.sqrt(var[FAR] / eps[FAR] ** 2 + var[NEAR] / eps[NEAR] ** 2)
    return out


def chi2(df):
    """chi2 of one common r (inverse-variance mean) over the rows, and ndf."""
    w = 1 / df.r_err ** 2
    mean = (w * df.r).sum() / w.sum()
    return float((w * (df.r - mean) ** 2).sum()), len(df) - 1


def show(title, df, chi2_rows=None):
    print(f"\n{title}\n" + df.to_string(float_format=lambda x: f"{x:.5f}"))
    if chi2_rows is not None and len(chi2_rows) > 1:
        c = chi2(chi2_rows)
        print(f"  chi2 of one common r over M >= 200 GeV: {c[0]:.1f}/{c[1]}")


print(f"m_Zd = {MZD} GeV, generated dR {DR}, both daughters |eta| < 2.4, Lxy {NEAR} and {FAR} cm")
for sel, what in SELS.items():
    for fs in ["summed", "2Mu2E", "4Mu"]:
        t, a = (T, ALL) if fs == "summed" else (T[T.final_state == fs], ALL[ALL.final_state == fs])
        df = slope(sel, ["m_med_GeV"], t, a)
        show(f"{sel} ({what}), final states {fs}:", df, df.loc[MS_CHI2])


# r per softer-muon pT bin, and standardised to the softer-muon pT mix of M >= 200 GeV pooled, over
# the bins with >= 20 dark photons in both Lxy bins at every M >= 200 GeV
for sel in ["baseNoLj_noTrigger", FULL]:
    df = slope(sel, ["soft_pt_bin", "m_med_GeV"])
    df = df[(df.n_10_30 >= 20) & (df.n_30_100 >= 20)]
    print(f"\n{sel}, per softer-muon pT bin (GeV), final states summed:")
    for s, g in df.groupby(level=0):
        g = g.droplevel(0)
        show(f"  softer muon {s}:", g, g.loc[[m for m in MS_CHI2 if m in g.index]])
    cnt = df.reset_index().pivot(index="soft_pt_bin", columns="m_med_GeV", values="n_10_30")
    good = cnt.index[cnt.reindex(columns=MS_CHI2).notna().all(axis=1)]
    w = ALL[ALL.soft_pt_bin.isin(good) & ALL.m_med_GeV.isin(MS_CHI2)].groupby("soft_pt_bin").n_genA.sum()
    w = w / w.sum()
    std = {}
    for m in MS_CHI2:
        g = df.xs(m, level="m_med_GeV").loc[good]
        e1, e2 = (w * g.eps_10_30).sum(), (w * g.eps_30_100).sum()
        v1 = (w ** 2 * g.eps_10_30 * (1 - g.eps_10_30) / g.n_10_30).sum()
        v2 = (w ** 2 * g.eps_30_100 * (1 - g.eps_30_100) / g.n_30_100).sum()
        std[m] = {"eps_10_30": e1, "eps_30_100": e2, "r": e2 / e1,
                  "r_err": e2 / e1 * np.sqrt(v1 / e1 ** 2 + v2 / e2 ** 2)}
    std = pd.DataFrame(std).T
    show(f"{sel}, standardised to the softer-muon pT mix {w.round(3).to_dict()}:", std, std)

# per lifetime sample: the Lxy shape inside each bin depends on the lifetime
for sel in ["baseNoLj_noTrigger", FULL]:
    df = slope(sel, ["m_med_GeV", "ctau_mm"])
    if sel == FULL:
        df[["r", "r_err"]].reset_index().to_csv(R_CSV, index=False, float_format="%.6g")
    df = df[(df.n_10_30 >= 100) & (df.n_30_100 >= 100)]
    show(f"{sel} per lifetime sample (>= 100 dark photons in both bins):", df)
