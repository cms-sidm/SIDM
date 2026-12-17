"""Homogeneity tests of the LJ and LJ-plus-vertex efficiencies in counts.csv.gz.

    python sidm/studies/vertexChi2/lj_vtx_eff/lj_vtx_eff_tests.py COUNTS OUT [LXY_TAIL]

COUNTS is counts.csv.gz of lj_vtx_eff_tables.py. Selection baseNoLj_noTrigger, both daughters
within |eta| < 2.4. Both efficiencies are per generated dark photon to muons: eps_LJ =
n_lj / n_genA (n_lj: the matched mu-type LJs with >= 2 muons, all vertex outcomes) and
eps_LJvtx = n_lj_pass / n_genA (those whose stored vertex has chi2/ndf < 5). In every test the
statistic is the chi2 of one common
efficiency across the groups of a cell (binomial, pooled estimate), summed over cells, with
ndf = sum over cells of (groups - 1) (lj_vtx_eff_common.test and summary). A group enters a cell
with >= MIN_N entries of the efficiency's denominator; a cell enters the test only if every group
in it also expects >= MIN_EXP passes and >= MIN_EXP failures under the cell's pooled efficiency.
The summaries give the test with MIN_N alone (suffix _minN) and with the expected-count rule, and
the cells and ndf the rule drops. Writes to OUT:

  test_final_state.csv  2Mu2E against 4Mu per (M, m_Zd), cells = (ctau, generated-Lxy bin), so that
                        the two final states' different event counts per lifetime sample do not
                        enter; without and with the Lxy tail cut.
  test_lifetime.csv     the ctau samples against each other at fixed (final state, M, m_Zd,
                        generated-Lxy bin), per (final state, M, m_Zd); cells "lxy": dR and pT
                        summed, cells "lxy_dr_pt": refined by the generated dR bin and the
                        softer-muon pT bin. With every bin of every sample ("lxy_tail" none) and
                        with each sample kept to the Lxy bins up to the one where its cumulative
                        share of dark photons reaches LXY_TAIL (default 0.5,
                        lj_vtx_eff_common.keep_bulk), the cut Figure A uses; kept_genA_share is
                        the share of the (final state, M, m_Zd) group's dark photons the cut keeps.
                        test_lifetime_cells.csv holds the cells "lxy".
  test_fixed_dr_pt.csv  the m_Zd values against each other at fixed (final state, M,
                        generated-Lxy bin, generated dR bin, softer-muon pT bin), lifetimes summed
                        inside a cell (the ctau grids differ between m_Zd values); per (M, Lxy
                        slice) the chi2/ndf and the share of the dark photons in cells that
                        enter the test (share_in_overlap; _minN: cells where at least two m_Zd
                        values have >= MIN_N entries).
  tests.txt             the summaries, after n_lj / n_genA_matched (matched mu-type LJs with
                        >= 2 muons per matched dark photon) by generated-Lxy range, over every
                        sample and per mediator mass.
"""
import os
import sys

import pathlib

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[4]))   # repository root
from sidm.studies.vertexChi2.lj_vtx_eff.lj_vtx_eff_common import (  # pylint: disable=wrong-import-position
    MIN_EXP, MIN_N, SEL, keep_bulk, load, summary, test)

COUNTS, OUT = sys.argv[1], sys.argv[2]
LXY_TAIL = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
os.makedirs(OUT, exist_ok=True)
LXY_SLICES = {"[1, 10)": ["[1, 3)", "[3, 10)"], "[10, 100)": ["[10, 30)", "[30, 100)"],
              "[100, 300)": ["[100, 300)"]}

T = load(COUNTS)
EFFS = {"eps_LJ": ("n_lj", "n_genA"), "eps_LJvtx": ("n_lj_pass", "n_genA")}
PRINT = ["eff", "cells_minN", "ndf_minN", "chi2_ndf_minN", "p_value_minN", "cells_used", "ndf",
         "chi2_ndf", "p_value", "cells_dropped", "ndf_dropped"]


def tail_name(tail):
    return "none" if tail is None else f"{tail:g}"


def cells_of(t, cell_keys, group_key):
    return pd.concat([test(t, cell_keys, group_key, *EFFS[e]).assign(eff=e) for e in EFFS])


def totals(c):
    """Per efficiency, over every cell of c: chi2/ndf with MIN_N alone and with the rule."""
    out = []
    for e, x in c.groupby("eff"):
        k = x[x.expected_ok]
        out.append(f"{e} chi2/ndf {x.chi2.sum() / x.ndf.sum():.3f} (cells {len(x)}, ndf "
                   f"{int(x.ndf.sum())}) -> {k.chi2.sum() / k.ndf.sum():.3f} (cells {len(k)}, ndf "
                   f"{int(k.ndf.sum())}; dropped {len(x) - len(k)} cells, "
                   f"{int(x.ndf.sum() - k.ndf.sum())} ndf)")
    return out


def table(s, keys):
    return ["  " + l for l in s[keys + PRINT].to_string(index=False, float_format="%.4g").splitlines()]


lines = [f"Selection {SEL}, both daughters within |eta| < 2.4. A group enters a cell with >= {MIN_N} "
         "entries; a cell enters the test only if every group in it expects",
         f">= {MIN_EXP} passes and >= {MIN_EXP} failures under the pooled efficiency. _minN: the test "
         "with the first rule alone; dropped: cells and ndf the expected-count rule removes.", ""]

# how many matched dark photons have an LJ the efficiencies count: n_lj / n_genA_matched
RANGES = {"< 10 cm": ["[0, 0.1)", "[0.1, 0.3)", "[0.3, 1)", "[1, 3)", "[3, 10)"],
          "10-30 cm": ["[10, 30)"], "30-100 cm": ["[30, 100)"], "100-300 cm": ["[100, 300)"]}


def lj_share(t):
    s = t.assign(lxy_range=t.lxy_bin.map({b: r for r, bs in RANGES.items() for b in bs})).groupby(
        "lxy_range")[["n_lj", "n_genA_matched"]].sum()
    return (s.n_lj / s.n_genA_matched).reindex(list(RANGES))


share = pd.DataFrame({"all": lj_share(T),
                      **{f"M = {m:g}": lj_share(x) for m, x in T.groupby("m_med_GeV")}}).T
lines += ["n_lj / n_genA_matched, the matched mu-type LJs with >= 2 muons per matched dark photon, "
          "by generated Lxy; every sample (both final states, every lifetime), and per M [GeV]:"]
lines += ["  " + l for l in share.to_string(float_format="%.3f").splitlines()]
lines.append("")

# final states, at fixed lifetime: both final states must share the ctau grid at every point
grid = T.groupby(["m_med_GeV", "m_Zd_GeV", "final_state"]).ctau_mm.apply(
    lambda x: tuple(sorted(set(x)))).unstack("final_state")
diff = grid[grid["2Mu2E"] != grid["4Mu"]]
if len(diff):
    raise ValueError(f"2Mu2E and 4Mu lifetimes differ at {len(diff)} (M, m_Zd) points:\n{diff}")
n_ct = sorted(set(grid["4Mu"].map(len)))
lines.append(f"2Mu2E and 4Mu share the ctau grid at all {len(grid)} (M, m_Zd) points "
             f"({' or '.join(map(str, n_ct))} lifetimes each).")
fs = []
for tail in (None, LXY_TAIL):
    t = keep_bulk(T, tail)
    sm = summary(cells_of(t, ["m_med_GeV", "m_Zd_GeV", "ctau_mm", "lxy_bin"], "final_state"),
                 ["m_med_GeV", "m_Zd_GeV", "eff"])
    sm.insert(0, "lxy_tail", tail_name(tail))
    fs.append(sm)
    lines.append(f"2Mu2E against 4Mu, per (M, m_Zd), cells = (ctau, generated-Lxy bin), Lxy tail cut "
                 f"{tail_name(tail)}:")
    for e, x in sm.groupby("eff"):
        lines.append(f"  {e}: p < 0.05 at {int((x.p_value_minN < 0.05).sum())} of {len(x)} points, "
                     f"max chi2/ndf {x.chi2_ndf_minN.max():.2f} (MIN_N alone); with the rule "
                     f"{int((x.p_value < 0.05).sum())} of {len(x)}, max {x.chi2_ndf.max():.2f}")
    lines += table(sm, ["m_med_GeV", "m_Zd_GeV"])
    lines.append("")
pd.concat(fs).to_csv(f"{OUT}/test_final_state.csv", index=False, float_format="%.6g")

# lifetimes
LT_GROUP = ["final_state", "m_med_GeV", "m_Zd_GeV"]
LT_CELLS = {"lxy": LT_GROUP + ["lxy_bin"], "lxy_dr_pt": LT_GROUP + ["lxy_bin", "gen_dr_bin",
                                                                      "soft_pt_bin"]}
lt_cells, lt = [], []
tot_all = T.groupby(LT_GROUP).n_genA.sum()
for tail in (None, LXY_TAIL):
    t = keep_bulk(T, tail)
    share = t.groupby(LT_GROUP).n_genA.sum() / tot_all
    for name, keys in LT_CELLS.items():
        c = cells_of(t, keys, "ctau_mm").assign(lxy_tail=tail_name(tail), cells=name)
        s = summary(c, ["lxy_tail", "cells"] + LT_GROUP + ["eff"])
        s["kept_genA_share"] = s.set_index(LT_GROUP).index.map(share)
        if name == "lxy":
            lt_cells.append(c)
        lt.append(s)
        lines += ["", f"Lifetimes against each other at fixed (final state, M, m_Zd, generated-Lxy bin"
                  + (", generated dR bin, softer-muon pT bin" if name == "lxy_dr_pt" else "")
                  + f"), Lxy tail cut {tail_name(tail)}: dark photons kept "
                  f"{t.n_genA.sum() / T.n_genA.sum():.3f} (per group {share.min():.3f} to "
                  f"{share.max():.3f}); all groups:"]
        lines += ["  " + l for l in totals(c)]
        lines += table(s, LT_GROUP)
pd.concat(lt_cells).to_csv(f"{OUT}/test_lifetime_cells.csv", index=False, float_format="%.6g")
pd.concat(lt).to_csv(f"{OUT}/test_lifetime.csv", index=False, float_format="%.6g")

# m_Zd at fixed (final state, Lxy bin, dR, pT); the Lxy slices only group the summary
out, mz_cells = [], []
for sl, bins in LXY_SLICES.items():
    s = T[T.lxy_bin.isin(bins)].assign(lxy_slice=sl)
    for e, (num, den) in EFFS.items():
        c = test(s, ["final_state", "m_med_GeV", "lxy_slice", "lxy_bin", "gen_dr_bin",
                     "soft_pt_bin"], "m_Zd_GeV", num, den).assign(eff=e)
        if len(c):
            mz_cells.append(c)
            sm = summary(c, ["m_med_GeV", "lxy_slice", "eff"])
            sm["n_total"] = sm.m_med_GeV.map(s.groupby("m_med_GeV")[den].sum())
            sm["share_in_overlap_minN"] = sm.n_minN / sm.n_total
            sm["share_in_overlap"] = sm.n / sm.n_total
            out.append(sm)
DR = pd.concat(out) if out else pd.DataFrame()
DR.to_csv(f"{OUT}/test_fixed_dr_pt.csv", index=False, float_format="%.6g")
lines += ["", "m_Zd values against each other at fixed (final state, M, generated-Lxy bin, generated dR "
          "bin, softer-muon pT bin), lifetimes summed, summarised per Lxy slice; share = dark "
          "photons in the cells of the test over all in that (M, slice):"]
lines += ["  " + l for l in totals(pd.concat(mz_cells))]
lines += table(DR, ["m_med_GeV", "lxy_slice"])
lines += ["  " + l for l in DR[["m_med_GeV", "lxy_slice", "eff", "share_in_overlap_minN",
                                "share_in_overlap"]].to_string(index=False, float_format="%.4g").splitlines()]
open(f"{OUT}/tests.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
