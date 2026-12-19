"""AN figures: LJ efficiency and LJ-plus-vertex efficiency against the generated Lxy and dR.

    python sidm/studies/vertexChi2/lj_vtx_eff/lj_vtx_eff_figures.py COUNTS OUTDIR \
        [--final-state pooled|4Mu|2Mu2E] [--lxy-tail Q] [--tag TAG]

COUNTS is counts.csv.gz of lj_vtx_eff_tables.py. Selection baseNoLj_noTrigger, both daughter
muons within |eta| < 2.4, lifetimes summed per (M, m_Zd). Both efficiencies are per generated
dark photon to muons. Left column: eps_LJ = n_lj / n_genA, the matched mu-type LJs (dR < 0.4)
with >= 2 muons (PF plus DSA). Right column: eps_LJvtx = n_lj_pass / n_genA, those of them whose
stored dimuon vertex has chi2/ndf < 5. Clopper-Pearson 68% intervals; a bin is drawn only when
its denominator n_genA holds >= 20.

--final-state: "pooled" sums 2Mu2E and 4Mu, "4Mu" draws 4Mu only (2Mu2E stays in the tables).
--lxy-tail Q: drop, per lifetime sample, the generated-Lxy bins beyond the bin where the
sample's cumulative share of dark photons first reaches Q, so that no sample enters deep in
its exponential tail (lj_vtx_eff_common.keep_bulk; default: keep every bin).
--tag: appended to the output names.

Writes, as vector PDF with PNG previews at 100 dpi:
  lj_vtx_eff_vs_lxy      Figure A: x = generated Lxy, curves m_Zd = 0.25, 1.2, 5 GeV, rows
                         M = 200, 500, 1000 GeV.
  lj_vtx_eff_vs_gen_dr   Figure B: x = generated daughter dR, M = 500 GeV, curves per m_Zd,
                         rows generated Lxy [1, 10), [10, 100), [100, 300) cm.
with <name>_values.csv beside each: every drawn point (row, efficiency, m_Zd, bin, numerator k,
denominator n, efficiency and its interval), and figure_b_soft_pt.csv: per Figure B row, m_Zd and
dR bin, the dark photons by softer-muon pT bin and the bin holding the median, for the caption.
"""
import argparse
import os
import pathlib
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))   # repository root
from sidm.studies.truth_kinematics_forAN import an_style  # pylint: disable=wrong-import-position
from sidm.studies.vertexChi2.lj_vtx_eff.lj_vtx_eff_common import (  # pylint: disable=wrong-import-position
    LXY_BINS, MIN_N, load)

DR_BINS = ["[0, 0.002)", "[0.002, 0.005)", "[0.005, 0.01)", "[0.01, 0.02)", "[0.02, 0.05)",
           "[0.05, 0.1)", "[0.1, 0.2)", "[0.2, 0.5)"]
PT_BINS = ["[0, 10)", "[10, 20)", "[20, 50)", "[50, 100)", "[100, 200)", "[200, 500)", ">= 500"]
MASSES = [200.0, 500.0, 1000.0]
MZDS = [0.25, 1.2, 5.0]
COLORS = {0.25: "#5790fc", 1.2: "#f89c20", 5.0: "#964a8b"}
MARKERS = {0.25: "o", 1.2: "s", 5.0: "^"}
B_MASS = 500.0
B_SLICES = [("[1, 10)", ["[1, 3)", "[3, 10)"]), ("[10, 100)", ["[10, 30)", "[30, 100)"]),
            ("[100, 300)", ["[100, 300)"])]
FONT = 18          # 15-in-wide figures: prints at ~9 pt
# Legend titles carry the subscripts Z_d and L_xy. A mathtext subscript is 0.7 of the font size,
# so at the print scale of 7.5 / 15.1 it prints at >= 7 pt from a title font of 20.1 up.
TITLE_FONT = 21


def clopper_pearson(k, n, cl=0.6827):
    a = (1 - cl) / 2
    lo = np.where(k > 0, stats.beta.ppf(a, k, n - k + 1), 0.0)
    hi = np.where(k < n, stats.beta.ppf(1 - a, k + 1, n - k), 1.0)
    return lo, hi


def draw(ax, k, n, x, mzd, dx, bins):
    """Draw the bins with n >= MIN_N; return them as rows (bin, k, n, eff, lo, hi)."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    ok = n >= MIN_N
    if not ok.any():
        return []
    e = k[ok] / n[ok]
    lo, hi = clopper_pearson(k[ok], n[ok])
    ax.errorbar(x[ok] + dx, e, yerr=[e - lo, hi - e], color=COLORS[mzd], marker=MARKERS[mzd],
                markersize=9, linewidth=1.8, elinewidth=1.6, capsize=0,
                label=f"{mzd:g}")
    return [dict(bin=b, k=int(kk), n=int(nn), eff=ee, lo=ll, hi=hh) for b, kk, nn, ee, ll, hh
            in zip(np.asarray(bins)[ok], k[ok], n[ok], e, lo, hi)]


def drawable(t, key, bins):
    """The bins in which some m_Zd has >= MIN_N in the denominator n_genA of both efficiencies."""
    s = t.groupby(["m_Zd_GeV", key])[["n_genA"]].sum()
    ok = s[s.n_genA >= MIN_N].index.get_level_values(key)
    return [b for b in bins if b in set(ok)]


def panels(axes_row, t, key, bins):
    x = np.arange(len(bins))
    values = []
    for mzd, dx in zip(MZDS, (-0.15, 0.0, 0.15)):
        s = t[t.m_Zd_GeV == mzd].groupby(key)[["n_genA", "n_lj_pass",
                                              "n_lj"]].sum().reindex(bins, fill_value=0)
        for eff, (num, den), ax in (("eps_LJ", ("n_lj", "n_genA"), axes_row[0]),
                                    ("eps_LJvtx", ("n_lj_pass", "n_genA"), axes_row[1])):
            values += [dict(efficiency=eff, m_Zd_GeV=mzd, **v)
                       for v in draw(ax, s[num], s[den], x, mzd, dx, bins)]
    for ax in axes_row:
        ax.set_xticks(x, bins, rotation=35, ha="right", rotation_mode="anchor")
        ax.tick_params(axis="x", which="minor", bottom=False, top=False)
        ax.set_xlim(-0.6, len(bins) - 0.4)
        ax.set_ylim(0, 1.5)
        ax.set_yticks(np.linspace(0, 1, 6))
    return values


def figure(t, rows, key, bins, xtitle, row_title):
    # categories with no point in any panel are left off the axis
    used = set().union(*(drawable(sub, key, bins) for _, _, sub in rows))
    bins = [b for b in bins if b in used]
    fig, axes = plt.subplots(len(rows), 2, figsize=(15, 17), layout="constrained", sharex=True)
    fig.get_layout_engine().set(h_pad=0.25, hspace=0.04)   # room for each row's CMS label
    values = []
    for r, (label, row, sub) in enumerate(rows):
        values += [dict(row=row, **v) for v in panels(axes[r], sub, key, bins)]
        axes[r, 0].set_ylabel(r"$\varepsilon_{\mathrm{LJ}}$")
        axes[r, 1].set_ylabel(r"$\varepsilon_{\mathrm{LJ+vtx}}$")
        for c in range(2):
            # one row in the empty band above 1: the efficiencies stay below it
            axes[r, c].legend(loc="upper left", ncol=3, fontsize=TITLE_FONT,
                              title=f"{row_title}{label}\n" + r"$m_{Z_d}$ [GeV]:",
                              title_fontsize=TITLE_FONT, handlelength=1.2, columnspacing=1.0,
                              borderaxespad=0.3, alignment="left")
    for ax in axes[-1]:
        ax.set_xlabel(xtitle)
    an_style.cms_sim_labels(axes.ravel())
    return fig, pd.DataFrame(values)


def soft_pt_table(t):
    rows = []
    s = t[t.m_med_GeV == B_MASS]
    for label, bins in B_SLICES:
        x = s[s.lxy_bin.isin(bins)]
        for mzd in MZDS:
            for dr in DR_BINS:
                c = (x[(x.m_Zd_GeV == mzd) & (x.gen_dr_bin == dr)].groupby("soft_pt_bin").n_genA
                     .sum().reindex(PT_BINS, fill_value=0))
                if c.sum() == 0:
                    continue
                med = PT_BINS[int(np.searchsorted(c.cumsum().to_numpy(), c.sum() / 2))]
                rows.append(dict(lxy_slice=label, m_Zd_GeV=mzd, gen_dr_bin=dr,
                                 n_genA=int(c.sum()), median_soft_pt_bin=med,
                                 **{f"n_pt_{b}": int(v) for b, v in c.items()}))
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("counts")
    p.add_argument("outdir")
    p.add_argument("--final-state", default="pooled", choices=["pooled", "4Mu", "2Mu2E"])
    p.add_argument("--lxy-tail", type=float, default=None)
    p.add_argument("--tag", default="", help="appended to the output names")
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    an_style.set_style()
    an_style.FIG_DIR = a.outdir
    t = load(a.counts, a.final_state, a.lxy_tail)
    fs = {"pooled": r"$2\mu 2e$ + $4\mu$", "4Mu": r"$4\mu$", "2Mu2E": r"$2\mu 2e$"}[a.final_state]
    figs = {
        "lj_vtx_eff_vs_lxy": figure(
            t, [(f"{m:g} GeV, {fs}", f"M = {m:g} GeV", t[t.m_med_GeV == m]) for m in MASSES],
            "lxy_bin",
            LXY_BINS, r"Generated $Z_d$ $L_{xy}$ [cm]", "M = "),
        "lj_vtx_eff_vs_gen_dr": figure(
            t, [(f"{lab} cm", f"M = {B_MASS:g} GeV, Lxy {lab} cm",
                 t[(t.m_med_GeV == B_MASS) & t.lxy_bin.isin(b)]) for lab, b in B_SLICES],
            "gen_dr_bin", DR_BINS,
            r"Generated $\Delta R$ of the $Z_d$ daughter muons",
            f"M = {B_MASS:g} GeV, {fs}, $L_{{xy}}$ "),
    }
    for name, (fig, values) in figs.items():
        name += a.tag
        an_style.save(fig, name)
        fig.savefig(os.path.join(a.outdir, f"{name}.png"), dpi=100)
        plt.close(fig)
        values.insert(0, "final_state", a.final_state)
        values.to_csv(os.path.join(a.outdir, f"{name}_values.csv"), index=False,
                      float_format="%.5f")
    soft_pt_table(t).to_csv(os.path.join(a.outdir, f"figure_b_soft_pt{a.tag}.csv"), index=False)


if __name__ == "__main__":
    main()
