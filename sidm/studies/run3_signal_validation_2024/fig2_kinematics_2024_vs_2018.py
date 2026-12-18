"""Lepton pT and the dR between the two leptons of a dark photon, 2024 against 2018, with the 2018 generator
filter applied to the events of both years (the 2018 production applied it at generation).

Input: the npz of gen_read_2024_vs_2018.py. Three points, m(Zd) = 1.2 GeV and M = 200, 500, 800 GeV at
30 cm mean transverse decay length in the lab; one column per final state. Each distribution is normalised
to unit area; the ratio panel is 2024 / 2018 in bins with at least MIN_COUNT entries in each year.
Statistical uncertainties come from the event-level bootstrap replicas of the npz: the ratio's error bar is the
standard deviation of the replica ratios. At this binning the per-bin errors come out as per-entry multinomial
errors; the replicas matter for the correlations, between bins (an event fills two dark photons and four leptons)
and between pT and dR of the same events. The shape chi2 sums, over the drawn bins (MIN_COUNT in both years, centre
inside the x range), (f24 - f18)^2 / var(f24 - f18), f the unit-area fractions and the variance taken over the
replicas. Each term has expectation 1 under equal shapes (the replica variance includes the unit-area
constraint), so ndf is the number of bins. shape_p is the chi2 probability for ndf; shape_p_corr takes the bin
correlations of the replicas into account by scaling the chi2 to its mean and variance under equal shapes
(Satterthwaite), and is the one to quote. The sum over the twelve comparisons includes the pT-dR correlations of
the same sample. The numbers a caption needs (events, filter pass fractions, means, chi2) go to
fig2_numbers.json, beside this builder.

Usage: python -I fig2_kinematics_2024_vs_2018.py <gen_2024_vs_2018.npz> <outdir>
"""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
from scipy.stats import chi2 as chi2_dist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style2024 as S  # noqa: E402  # pylint: disable=wrong-import-position

H = np.load(sys.argv[1])
OUT = sys.argv[2]
CHANNELS = {"4Mu": r"4$\mu$", "2Mu2E": r"2$\mu$2e"}
MASSES = (200, 500, 800)
MCOL = {200: "#1f77b4", 500: "#2ca02c", 800: "#d62728"}
YLS = S.ELS
MIN_COUNT = 200
WIDTH = 14.0
RATIO_YLIM = (0.7, 1.3)
FS = S.min_fs(WIDTH)
FILTER = "Both years: $\\geq$4 prompt e/$\\mu$\nwith $p_T$ > 4 GeV, $|\\eta|$ < 2.4"
QUANT = {"pt": dict(merge=10, xlabel=r"lepton $p_T$  [GeV]", xlim=(0, 400), logx=False, logy=True,
                    ylabel="Fraction of leptons / 10 GeV", name="fig2a_lepton_pt_2024_vs_2018",
                    filter_xy=(0.03, 0.02, "left", "bottom")),
         "dr": dict(merge=10, xlabel=r"$\Delta R(\ell\ell)$ per dark photon", xlim=(2e-3, 0.5),
                    logx=True, logy=False, ylabel="Fraction of dark photons", name="fig2b_pair_dr_2024_vs_2018",
                    filter_xy=(0.945, 0.66, "right", "top"))}


def rebin(h, merge):
    return h[: (len(h) // merge) * merge].reshape(-1, merge).sum(axis=1)


def sig(x, n):
    """x rounded to n significant figures, as a plain float."""
    return float(f"{float(x):.{n}g}")


def rho2_sum(a, b=None):
    """Sum of the squared correlations, over the replicas (rows), between the columns of a and of b, or of a with
    itself without the diagonal; each r^2 less its sampling bias (1 - r^2)^2 / (N - 1)."""
    n = a.shape[0]
    za = (a - a.mean(axis=0)) / a.std(axis=0)
    zb = za if b is None else (b - b.mean(axis=0)) / b.std(axis=0)
    r = za.T @ zb / n
    r2 = r ** 2 - (1 - r ** 2) ** 2 / (n - 1)
    if b is None:
        np.fill_diagonal(r2, 0.0)
    return float(r2.sum())


def scaled_sf(x, mean, half_var):
    """P(X > x) for X = a * chi2(nu) with mean `mean` and variance 2 * half_var (Satterthwaite)."""
    a = half_var / mean
    return float(chi2_dist.sf(x / a, mean ** 2 / half_var))


DBOOT = {}


def plain(v, _):
    return f"{v:g}"


numbers = {"filter": FILTER, "points": {}}
for chan in CHANNELS:
    for m in MASSES:
        d = {}
        for y in ("2018", "2024"):
            k = f"{y}_{chan}_{m}"
            n, npass = int(H[f"{k}_n"]), int(H[f"{k}_n_pass"])
            d[y] = dict(files=int(H[f"{k}_nfiles"]), events=n, events_pass_filter=npass,
                        filter_pass_fraction=round(npass / n, 4),
                        leptons_after_filter=int(H[f"{k}_pt_pass"].sum()),
                        dark_photons_after_filter=int(H[f"{k}_dr_pass"].sum()),
                        # outside the stored range: leptons with pT > 500 GeV; dark photons with dR outside
                        # 0.001-2, which are pairs whose eta and phi, stored with 8-bit mantissas, give dR < 0.001
                        leptons_outside_range_frac=sig(1 - H[f"{k}_pt_pass"].sum() / (4 * npass), 2),
                        dark_photons_outside_range_frac=sig(1 - H[f"{k}_dr_pass"].sum() / (2 * npass), 2))
            # means from the storage bins (1 GeV in pT, 100 per decade in dR), with and without the filter
            for q, ctr in (("pt", 0.5 * (H["pt_edges"][:-1] + H["pt_edges"][1:])),
                           ("dr", np.sqrt(H["dr_edges"][:-1] * H["dr_edges"][1:]))):
                for sel in ("pass", "all"):
                    h = H[f"{k}_{q}_{sel}"]
                    d[y][f"mean_{q}_{'filter' if sel == 'pass' else 'no_filter'}"] = sig((h * ctr).sum() / h.sum(), 6)
        # 2024 against 2018 in percent; after the filter with the spread of the event-level bootstrap replicas
        for q in ("pt", "dr"):
            be = H[f"{q}_edges"][::10]
            bc = np.sqrt(be[:-1] * be[1:]) if q == "dr" else 0.5 * (be[:-1] + be[1:])
            mb = {}
            for y in ("2018", "2024"):
                b = H[f"{y}_{chan}_{m}_{q}_pass_boot"].astype(float)
                mb[y] = (b * bc[: b.shape[1]]).sum(axis=1) / b.sum(axis=1)
            for tag in ("filter", "no_filter"):
                d[f"{q}_mean_shift_{tag}_pct"] = sig(100 * (d["2024"][f"mean_{q}_{tag}"] / d["2018"][f"mean_{q}_{tag}"] - 1), 3)
            d[f"{q}_mean_shift_filter_pct_err"] = sig(100 * np.std(mb["2024"] / mb["2018"]), 2)
        numbers["points"][f"{chan}_M{m}"] = d

S.set_style()
for q, cfg in QUANT.items():
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH, 9.5), sharex="col", layout="constrained",
                            gridspec_kw=dict(height_ratios=[3, 1.2]))
    edges = H[f"{q}_edges"][:: cfg["merge"]]
    for col, (chan, clab) in enumerate(CHANNELS.items()):
        ax, rx = axs[0, col], axs[1, col]
        for m in MASSES:
            raw = {y: rebin(H[f"{y}_{chan}_{m}_{q}_pass"], cfg["merge"]) for y in ("2018", "2024")}
            boot = {y: H[f"{y}_{chan}_{m}_{q}_pass_boot"].astype(float) for y in raw}
            assert all(boot[y].shape[1] == len(raw[y]) for y in raw), "bootstrap binning is not the drawn one"
            e = edges[: len(raw["2018"]) + 1]
            frac = {y: raw[y] / raw[y].sum() for y in raw}
            fboot = {y: boot[y] / boot[y].sum(axis=1, keepdims=True) for y in raw}
            for y in ("2018", "2024"):
                ax.stairs(frac[y], e, color=MCOL[m], ls=YLS[y], lw=2.2)
            ctr = np.sqrt(e[:-1] * e[1:]) if cfg["logx"] else 0.5 * (e[:-1] + e[1:])
            ok = (raw["2018"] >= MIN_COUNT) & (raw["2024"] >= MIN_COUNT) \
                & (ctr >= cfg["xlim"][0]) & (ctr <= cfg["xlim"][1])
            with np.errstate(divide="ignore", invalid="ignore"):
                r = frac["2024"] / frac["2018"]
                err = np.std(fboot["2024"] / fboot["2018"], axis=0)
            rx.errorbar(ctr[ok], r[ok], yerr=err[ok], fmt="o", ms=4, color=MCOL[m], elinewidth=1.5)
            off = ok & ((r - err < RATIO_YLIM[0]) | (r + err > RATIO_YLIM[1]))
            if off.any():
                print(f"WARNING {q} {chan} M={m}: {int(off.sum())} ratio points leave the panel", flush=True)
            # shape chi2 over the drawn bins, variance of the fraction difference from the replicas
            dboot = fboot["2024"] - fboot["2018"]
            var = np.var(dboot, axis=0)
            chi2 = float(np.sum((frac["2024"][ok] - frac["2018"][ok]) ** 2 / var[ok]))
            nb = int(ok.sum())
            DBOOT[(chan, m, q)] = (chi2, dboot[:, ok])
            s_off = rho2_sum(dboot[:, ok])
            pt = numbers["points"][f"{chan}_M{m}"]
            pt[f"{q}_shape_chi2"] = round(chi2, 1)
            pt[f"{q}_shape_ndf"] = nb
            pt[f"{q}_shape_p"] = sig(chi2_dist.sf(chi2, nb), 2)
            pt[f"{q}_shape_p_corr"] = sig(scaled_sf(chi2, nb, nb + s_off), 2)
            pt[f"{q}_shape_offdiag_rho2"] = sig(s_off, 2)
            pt[f"{q}_max_abs_ratio_dev_drawn"] = round(float(np.max(np.abs(r[ok] - 1))), 3)
            pt[f"{q}_ratio_err_over_poisson"] = round(float(np.median(
                err[ok] / (r[ok] * np.sqrt(1.0 / raw["2024"][ok] + 1.0 / raw["2018"][ok])))), 2)
        ax.set_ylabel(cfg["ylabel"] if col == 0 else "")
        rx.set_ylabel("2024 / 2018" if col == 0 else "")
        rx.axhline(1, color="gray", lw=1)
        rx.set_ylim(*RATIO_YLIM)
        rx.set_xlabel(cfg["xlabel"])
        rx.set_xlim(*cfg["xlim"])
        if cfg["logx"]:
            rx.set_xscale("log")
            rx.xaxis.set_major_formatter(FuncFormatter(plain))
            rx.xaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
            rx.xaxis.set_minor_formatter(NullFormatter())
        if cfg["logy"]:
            ax.set_yscale("log")
            ax.set_ylim(1e-6, 30)                 # below 1e-5: the filter text; above 1: the legend, clear of the curves
        else:
            ax.set_ylim(0, ax.get_ylim()[1] * 1.8)
        handles = [Line2D([], [], color=MCOL[m], lw=2.2, label=f"M = {m} GeV") for m in MASSES]
        handles += [Line2D([], [], color="gray", ls=YLS[y], lw=2.2, label=y) for y in ("2018", "2024")]
        ax.legend(handles=handles, loc="upper right", fontsize=FS, ncol=2,
                  title=rf"{clab}, $m(Z_d)$ = 1.2 GeV, $\langle L_{{xy}}\rangle$ = 30 cm", title_fontsize=FS, **S.LEG)
    fx, fy, fha, fva = cfg["filter_xy"]
    axs[0, 0].text(fx, fy, FILTER, transform=axs[0, 0].transAxes, fontsize=FS, ha=fha, va=fva)
    S.labels(axs[0], S.RLABEL_BOTH, every_panel=False)
    S.save(fig, OUT, cfg["name"])
    plt.close(fig)

# the twelve comparisons together: independent samples, but pT and dR of one sample share events
tot_chi2 = sum(c for c, _ in DBOOT.values())
tot_n = sum(d.shape[1] for _, d in DBOOT.values())
half_var = tot_n + sum(rho2_sum(d) for _, d in DBOOT.values()) \
    + 2 * sum(rho2_sum(DBOOT[(chan, m, "pt")][1], DBOOT[(chan, m, "dr")][1]) for chan in CHANNELS for m in MASSES)
numbers["all_twelve"] = dict(shape_chi2=round(tot_chi2, 1), bins=tot_n, shape_p=sig(chi2_dist.sf(tot_chi2, tot_n), 2),
                             shape_p_corr=sig(scaled_sf(tot_chi2, tot_n, half_var), 2),
                             chi2_sd_under_equal_shapes=sig(np.sqrt(2 * half_var), 3))

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig2_numbers.json"), "w") as f:   # beside the builder
    json.dump(numbers, f, indent=1)
print(json.dumps(numbers, indent=1))
