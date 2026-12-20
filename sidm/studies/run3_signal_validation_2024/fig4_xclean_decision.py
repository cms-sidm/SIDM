"""Figure 4, step 3: the DSA cross-cleaning decision (cut "all") on the inputs rebuilt from MiniAOD tracks against the
AOD-level inputs (EXONanoAOD of the same chain jobs, segment count nDTSegments + ceil(trkNumCSCHits / 6)), on the
48 samples of the 2024 grid at 0.3 and 3 cm mean transverse decay length, against the generated Lxy of the DSA muon
(left) and the dR to the nearest PF muon passing the cross-cleaning's PF cuts (right).

Top: fraction of selected DSA muons kept by each side. Bottom: share of DSA muons with different decisions, by
direction. The two decay-length groups are summed (per-group totals in fig4_numbers.json). Against Lxy their kept
fractions agree bin by bin (binomial chi2 7.5 for 8 bins with >= 200 muons in each group, p = 0.48); against dR
they do not (the 3 cm group keeps 0.7-2.4 points more on the AOD-level side, 0.7-3.0 on the rebuilt one, in every bin from
dR 0.001 to 0.4; 82.4 for 10 bins), so
the dR panel's kept fractions are those of the sum, 49-52% from each group in those bins (fig4_numbers.json,
groups_0p3_vs_3cm). The disagreement shares are a paired comparison of the two sides on the same
muons: 0.19% (0.3 cm) and 0.22% (3 cm) of the DSA muons with a generated match, 0.21 and 0.26% of all. The Lxy panel leaves out the 1.0% of DSA muons with no
generated muon within dR < 0.3 (1,496, of which 49 = 3.3% have different decisions; fig4_numbers.json).
Bins with fewer than MIN_N muons are not drawn in the top panels, fewer than MIN_N_DIFF in the bottom ones (a
disagreement rate of a few per mille needs a few hundred muons per bin to be told from zero); error bars are 68%
Clopper-Pearson intervals.

usage: python -I fig4_xclean_decision.py fig4_counts.json OUT_DIR
"""
import json
import os
import sys

import numpy as np
from matplotlib.ticker import LogLocator, MaxNLocator, NullFormatter, FuncFormatter
from scipy.stats import beta

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style2024 as S  # noqa: E402  # pylint: disable=wrong-import-position

C = json.load(open(sys.argv[1]))
OUT = sys.argv[2]
MIN_N = 20
MIN_N_DIFF = 200
WIDTH = 13.0
FS = S.min_fs(WIDTH)
BOT_YMAX = {"lxy": 1.1, "dr": 8.0}   # [%]; the highest bars end at 1.03% (last Lxy bin) and 6.9% (dR 0.4-0.7)
COL_REF, COL_OURS = "#000000", S.ECOL["2024"]


def cp(k, n, cl=0.6827):
    k, n = np.asarray(k, float), np.asarray(n, float)
    a = (1 - cl) / 2
    lo = np.where(k > 0, beta.ppf(a, k, n - k + 1), 0.0)
    hi = np.where(k < n, beta.ppf(1 - a, k + 1, n - k), 1.0)
    return lo, hi


def series(rows, key, min_n):
    n = np.array([r["n"] for r in rows]); k = np.array([r[key] for r in rows])
    ok = n >= min_n
    f = np.where(ok, k / np.maximum(n, 1), np.nan)
    lo, hi = cp(k, np.maximum(n, 1))
    return ok, f, f - lo, hi - f


def plain(v, _):
    return f"{v:g}"


S.set_style()
import matplotlib.pyplot as plt  # noqa: E402  # after the style

fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 9.6), sharex="col", layout="constrained",
                         gridspec_kw=dict(height_ratios=[3, 1.7]))
rows_all = C["groups"]["all"]
for col, (var, edges, xlab) in enumerate((("lxy", C["lxy_edges_cm"], r"generated $L_{xy}$ of the DSA muon  [cm]"),
                                         ("dr", C["dr_edges"], r"$\Delta R$(DSA muon, nearest PF muon)"))):
    e = np.array(edges); x = np.sqrt(e[:-1] * e[1:]); xerr = (x - e[:-1], e[1:] - x)
    rows = rows_all[var]
    top, bot = axes[0, col], axes[1, col]
    for key, col_, mk, lab in (("kept_ref", COL_REF, "o", "AOD-level inputs (EXONanoAOD)"),
                               ("kept_ours", COL_OURS, "s", "rebuilt from MiniAOD tracks")):
        ok, f, el, eh = series(rows, key, MIN_N)
        top.errorbar(x[ok], f[ok], xerr=(xerr[0][ok], xerr[1][ok]), yerr=(el[ok], eh[ok]), fmt=mk, color=col_,
                     mfc="none" if key == "kept_ref" else col_, ms=9 if key == "kept_ref" else 6, lw=1.8, label=lab)
    for key, col_, mk, lab in (("refkept_oursrem", COL_OURS, "v", "removed by rebuilt only"),
                               ("refrem_ourskept", COL_REF, "^", "removed by AOD-level only")):
        ok, f, el, eh = series(rows, key, MIN_N_DIFF)
        if ok.any() and 100 * (f[ok] + eh[ok]).max() > 0.95 * BOT_YMAX[var]:   # a bar ending at the frame looks cut
            raise SystemExit(f"{var} bottom panel: an error bar reaches {100 * (f[ok] + eh[ok]).max():.2f}%, within 5% "
                             f"of the top, BOT_YMAX {BOT_YMAX[var]}")
        bot.errorbar(x[ok], 100 * f[ok], xerr=(xerr[0][ok], xerr[1][ok]), yerr=(100 * el[ok], 100 * eh[ok]), fmt=mk,
                     color=col_, ms=8, lw=1.8, label=lab)
    top.set_yscale("log")
    top.set_ylim(0.02, 3)
    top.yaxis.set_major_formatter(FuncFormatter(plain))
    bot.set_ylim(-0.03 * BOT_YMAX[var], BOT_YMAX[var])   # zero-valued markers drawn whole
    bot.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 5, 10], prune="lower"))   # no 0 label next to the x labels
    bot.set_xlabel(xlab)
    for ax in (top, bot):
        ax.set_xscale("log")
        ax.set_xlim(e[0], e[-1])
        ax.xaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
        ax.xaxis.set_minor_formatter(NullFormatter())
    bot.xaxis.set_major_formatter(FuncFormatter(plain))
axes[0, 0].set_ylabel("Fraction of DSA muons kept")
axes[1, 0].set_ylabel("Different\ndecision [%]")
axes[0, 0].legend(loc="upper left", fontsize=FS, title="2024 signal, 48 samples\n" + r"$\langle L_{xy}\rangle$ = 0.3 and 3 cm", title_fontsize=FS,
                  **S.LEG)
axes[1, 1].legend(loc="upper left", fontsize=FS, **S.LEG)
S.labels(axes[0], S.RLABEL_2024, every_panel=False)
S.save(fig, OUT, "fig4_xclean_decision_2024")
