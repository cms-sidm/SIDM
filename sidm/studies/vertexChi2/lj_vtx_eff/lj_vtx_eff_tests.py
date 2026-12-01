"""Homogeneity tests of the LJ and vertex efficiencies in counts.csv.gz.

    python sidm/studies/vertexChi2/lj_vtx_eff/lj_vtx_eff_tests.py COUNTS OUT [LXY_TAIL]

COUNTS is counts.csv.gz of lj_vtx_eff_tables.py. Selection baseNoLj_noTrigger, both daughters
within |eta| < 2.4. eps_LJ = n_genA_matched / n_genA; eps_vtx = n_lj_pass / (all outcomes of
the matched mu-type LJs with >= 2 muons). In every test a cell enters with each of its groups
holding >= MIN_N entries of the efficiency's denominator, and the statistic is the chi2 of one
common efficiency across the groups of the cell (binomial, pooled estimate), summed over cells,
with ndf = sum over cells of (groups - 1). Writes to OUT:

  test_final_state.csv  2Mu2E against 4Mu per (M, m_Zd), cells = generated-Lxy bins, lifetimes
                        summed, without and with the Lxy tail cut.
  test_lifetime.csv     the ctau samples against each other at fixed (final state, M, m_Zd,
                        generated-Lxy bin), dR and pT summed, per (final state, M, m_Zd); with
                        every bin of every sample ("lxy_tail" none) and with each sample kept to
                        the Lxy bins up to the one where its cumulative share of dark photons
                        reaches LXY_TAIL (default 0.5, lj_vtx_eff_common.keep_bulk), the cut
                        Figure A uses. test_lifetime_cells.csv holds the cells.
  test_fixed_dr_pt.csv  the m_Zd values against each other at fixed (M, Lxy slice, generated
                        dR bin, softer-muon pT bin), final states and lifetimes summed; per (M,
                        Lxy slice) the chi2/ndf and the dark photons in cells where at least two
                        m_Zd values have >= MIN_N entries.
  tests.txt             the summaries.
"""
import os
import sys

import pathlib

import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[4]))   # repository root
from sidm.studies.vertexChi2.lj_vtx_eff.lj_vtx_eff_common import (  # pylint: disable=wrong-import-position
    MIN_N, SEL, keep_bulk, load)

COUNTS, OUT = sys.argv[1], sys.argv[2]
LXY_TAIL = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
os.makedirs(OUT, exist_ok=True)
LXY_SLICES = {"[1, 10)": ["[1, 3)", "[3, 10)"], "[10, 100)": ["[10, 30)", "[30, 100)"],
              "[100, 300)": ["[100, 300)"]}

T = load(COUNTS)
EFFS = {"eps_LJ": ("n_genA_matched", "n_genA"), "eps_vtx": ("n_lj_pass", "n_lj")}


def homogeneity(k, n):
    """chi2 and ndf of one common binomial fraction across groups (arrays k, n)."""
    p = k.sum() / n.sum()
    if p <= 0 or p >= 1:
        return 0.0, len(n) - 1
    return float((((k - n * p) ** 2) / (n * p * (1 - p))).sum()), len(n) - 1


def test(df, cell_keys, group_key, eff, min_groups=2):
    """Per cell: groups with >= MIN_N entries; chi2 over the cells with >= min_groups of them."""
    num, den = EFFS[eff]
    g = df.groupby(cell_keys + [group_key])[[num, den]].sum().reset_index()
    rows = []
    for cell, c in g.groupby(cell_keys):
        ok = c[c[den] >= MIN_N]
        if len(ok) < min_groups:
            continue
        chi2, ndf = homogeneity(ok[num].to_numpy(float), ok[den].to_numpy(float))
        rows.append(dict(zip(cell_keys, cell if isinstance(cell, tuple) else (cell,)),
                         eff=eff, groups=len(ok), n=int(ok[den].sum()), n_cell=int(c[den].sum()),
                         chi2=chi2, ndf=ndf,
                         eff_min=float((ok[num] / ok[den]).min()),
                         eff_max=float((ok[num] / ok[den]).max())))
    return pd.DataFrame(rows)


def summary(cells, keys):
    if cells.empty:
        return pd.DataFrame(columns=keys + ["eff", "cells_used", "n", "chi2", "ndf", "chi2_ndf",
                                            "p_value"])
    s =cells.groupby(keys + ["eff"]).agg(cells_used=("chi2", "size"), n=("n", "sum"),
                                          chi2=("chi2", "sum"), ndf=("ndf", "sum")).reset_index()
    s["chi2_ndf"] = s.chi2 / s.ndf
    s["p_value"] = stats.chi2.sf(s.chi2, s.ndf)
    return s


lines = [f"Selection {SEL}, both daughters within |eta| < 2.4, cells need >= {MIN_N} entries "
         "per group.", ""]

# final states
fs = []
for tail in (None, LXY_TAIL):
    t = keep_bulk(T, tail)
    c = pd.concat([test(t, ["m_med_GeV", "m_Zd_GeV", "lxy_bin"], "final_state", e) for e in EFFS])
    sm = summary(c, ["m_med_GeV", "m_Zd_GeV"])
    sm.insert(0, "lxy_tail", "none" if tail is None else f"{tail:g}")
    fs.append(sm)
    lines.append(f"2Mu2E against 4Mu, per (M, m_Zd), cells = generated-Lxy bins, lifetimes summed, "
                 f"Lxy tail cut {'none' if tail is None else tail}:")
    lines += ["  " + l for l in sm.to_string(index=False, float_format="%.4g").splitlines()]
    lines.append("")
pd.concat(fs).to_csv(f"{OUT}/test_final_state.csv", index=False, float_format="%.6g")

# lifetimes
LT_KEYS = ["final_state", "m_med_GeV", "m_Zd_GeV", "lxy_bin"]
lt_cells, lt = [], []
for tail in (None, LXY_TAIL):
    t = keep_bulk(T, tail)
    c = pd.concat([test(t, LT_KEYS, "ctau_mm", e) for e in EFFS]).assign(
        lxy_tail="none" if tail is None else f"{tail:g}")
    s = summary(c, ["lxy_tail", "final_state", "m_med_GeV", "m_Zd_GeV"])
    s["kept_genA_share"] = t.n_genA.sum() / T.n_genA.sum()
    lt_cells.append(c)
    lt.append(s)
    tot = c.groupby("eff")[["chi2", "ndf"]].sum()
    lines += ["", f"Lifetimes against each other at fixed (final state, M, m_Zd, generated-Lxy bin), "
              f"Lxy tail cut {'none' if tail is None else tail}: dark photons kept "
              f"{t.n_genA.sum() / T.n_genA.sum():.3f}; all groups: "
              + ", ".join(f"{e} chi2/ndf {r.chi2 / r.ndf:.3f} (ndf {int(r.ndf)})"
                          for e, r in tot.iterrows())]
    lines += ["  " + l for l in s.to_string(index=False, float_format="%.4g").splitlines()]
pd.concat(lt_cells).to_csv(f"{OUT}/test_lifetime_cells.csv", index=False, float_format="%.6g")
pd.concat(lt).to_csv(f"{OUT}/test_lifetime.csv", index=False, float_format="%.6g")

# m_Zd at fixed (dR, pT)
out = []
for sl, bins in LXY_SLICES.items():
    s = T[T.lxy_bin.isin(bins)].assign(lxy_slice=sl)
    for e in EFFS:
        c = test(s, ["m_med_GeV", "lxy_slice", "gen_dr_bin", "soft_pt_bin"], "m_Zd_GeV", e)
        num, den = EFFS[e]
        tot = s.groupby("m_med_GeV")[den].sum()
        if len(c):
            sm = summary(c, ["m_med_GeV", "lxy_slice"])
            sm["n_total"] = sm.m_med_GeV.map(tot)
            sm["share_in_overlap"] = sm.n / sm.n_total
            out.append(sm)
DR = pd.concat(out) if out else pd.DataFrame()
DR.to_csv(f"{OUT}/test_fixed_dr_pt.csv", index=False, float_format="%.6g")
lines += ["", "m_Zd values against each other at fixed (M, Lxy slice, generated dR bin, softer-muon "
          "pT bin), final states and lifetimes summed; n = dark photons (eps_LJ) or LJs (eps_vtx) in "
          "the overlapping cells, share = n over all in that (M, slice):"]
lines += ["  " + l for l in DR.to_string(index=False, float_format="%.4g").splitlines()]
open(f"{OUT}/tests.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
