"""Figure: trigger efficiency of the 2024 signal grid against the mean transverse decay length in the lab, for the
OR of the four paths of the analysis's `pass triggers` cut. Rows: 4mu, 2mu2e; columns: m(Zd); one line per
bound-state mass. Filled markers: all generated events; open markers: events that pass the 2018 generator
filter (the 2018 samples were made with it). Clopper-Pearson 68% intervals.

Also writes the numbers a caption needs (fig5_numbers.json, beside the input table).

Usage (notebook venv): python -I fig5_trigger_draw.py <trig_grid_2024.json> <outdir> [signal_grid.yaml]
(default: sidm/configs/signal_grid.yaml of this checkout; it gives the lab-frame factor of each grid point)
"""
import json
import os
import sys

import numpy as np
import yaml
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
from scipy.stats import beta

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style2024 as st  # noqa: E402  # pylint: disable=import-error,wrong-import-position
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = os.path.join(HERE, "..", "..", "configs", "signal_grid.yaml")
MBS_COL = {200: "#1f77b4", 500: "#2ca02c", 800: "#d62728", 1000: "#9467bd"}
CHANS = [("4Mu", r"4$\mu$"), ("2Mu2E", r"2$\mu$2e")]
MDPS = [0.25, 1.2, 5.0]
WIDTH, HEIGHT = 15.0, 10.5


def cp(k, n, cl=0.6827):
    a = (1 - cl) / 2
    lo = beta.ppf(a, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(1 - a, k + 1, n - k) if k < n else 1.0
    return k / n, k / n - lo, hi - k / n


def lab_lxy_cm(r, grid):
    return r["ctau_mm"] * grid[r["mbs"]][r["mdp"]]["labframe_factor"]


def main():
    d = json.load(open(sys.argv[1]))
    outdir = sys.argv[2]
    grid = yaml.safe_load(open(sys.argv[3] if len(sys.argv) > 3 else GRID))
    pts = d["points"]
    paths = d["meta"]["paths"]
    for r in pts:
        r["lxy"] = lab_lxy_cm(r, grid)

    st.set_style()
    fs = st.min_fs(WIDTH)
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, HEIGHT), sharex=True, sharey=True, layout="constrained")
    for row, (chan, chan_tex) in enumerate(CHANS):
        for col, mdp in enumerate(MDPS):
            ax = axes[row, col]
            for mbs, color in MBS_COL.items():
                rs = sorted([r for r in pts if r["chan"] == chan and r["mbs"] == mbs and r["mdp"] == mdp],
                            key=lambda r: r["lxy"])
                if not rs:
                    continue
                x = np.array([r["lxy"] for r in rs])
                for kk, nn, mk, ls in (("k_or", "n", "o", "-"), ("k_or_filt", "n_filt", "o", "--")):
                    e = np.array([cp(r[kk], r[nn]) for r in rs]) * 100
                    filled = kk == "k_or"
                    ax.errorbar(x, e[:, 0], yerr=e[:, 1:].T, fmt=mk, ls=ls, lw=1.8, ms=8, capsize=0,
                                color=color, mfc=color if filled else "white", mew=1.8)
            ax.set_xscale("log")
            ax.set_xlim(0.15, 600)
            ax.set_ylim(0, 100)
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            ax.xaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
            ax.xaxis.set_minor_formatter(NullFormatter())
            # 4mu efficiencies fill the upper half, 2mu2e ones the lower: the tag goes where the panel is empty
            ax.text(0.04, 0.04 if row == 0 else 0.95, f"{chan_tex}, $m(Z_d)$ = {mdp:g} GeV",
                    transform=ax.transAxes, ha="left", va="bottom" if row == 0 else "top", fontsize=fs)
            if row == 1 and col == 1:   # one label under the middle column: the three x axes are the same
                ax.set_xlabel(r"nominal $\langle L_{xy}\rangle$ of $Z_d$  [cm]")
            if col == 0:
                ax.set_ylabel("Trigger efficiency  [%]")
    hm = [Line2D([], [], color=c, marker="o", ls="-", ms=8, lw=1.8, label=f"{m} GeV") for m, c in MBS_COL.items()]
    hd = [Line2D([], [], color="0.3", marker="o", ls="-", ms=8, lw=1.8, label="all generated"),
          Line2D([], [], color="0.3", marker="o", mfc="white", ls="--", ms=8, mew=1.8, lw=1.8,
                 label="pass 2018 gen. filter")]
    # legends where the panels are empty: under the tag of the 2mu2e, 5 GeV panel (efficiencies there stay
    # below 46%), and in the lower band of the 4mu, 5 GeV panel (above 43%), over its tag
    axes[1, 2].legend(handles=hm, title="M", loc="upper right", bbox_to_anchor=(1.0, 0.86),
                      ncol=2, fontsize=fs, title_fontsize=fs, columnspacing=1.0, handlelength=1.6, **st.LEG)
    axes[0, 2].legend(handles=hd, title="events", loc="lower left", bbox_to_anchor=(0.0, 0.11), fontsize=fs,
                      title_fontsize=fs, handlelength=1.6, **st.LEG)
    st.labels(axes.flatten()[:3], st.RLABEL_2024, every_panel=False)
    st.save(fig, outdir, "fig5_trigger_eff_2024")
    plt.close(fig)

    # caption numbers
    def rng(key_k, key_n, sel):
        v = [100 * r[key_k] / r[key_n] for r in pts if sel(r)]
        return [round(min(v), 1), round(max(v), 1)] if v else None

    nominal = np.array([0.3, 3.0, 30.0, 150.0, 300.0])     # the five decay lengths of the grid
    for r in pts:
        r["lxy_nom"] = float(nominal[np.argmin(abs(np.log(nominal / r["lxy"])))])
    lxys = list(nominal)
    num = dict(
        points=len(pts), files_read=d["meta"]["files_read"], files_failed=len(d["meta"]["files_failed"]),
        events=sum(r["n"] for r in pts), paths=paths,
        denominators="all generated events; events passing the emulated 2018 generator filter",
        filter_acceptance_pct=rng("n_filt", "n", lambda r: True),
        or_eff_pct_by_chan_lxy={f"{c} {lx:g} cm": dict(all=rng("k_or", "n", lambda r, c=c, lx=lx: r["chan"] == c and r["lxy_nom"] == lx),
                                                       filt=rng("k_or_filt", "n_filt", lambda r, c=c, lx=lx: r["chan"] == c and r["lxy_nom"] == lx))
                                for c, _ in CHANS for lx in lxys},
        # share of OR-firing events that each path fires (all events), per nominal decay length: summed
        # over the grid, the 100,000-event points at 30 cm would carry 93% of the weight
        path_share_of_or_pct_by_lxy={f"{lx:g} cm": {
            p: round(100 * sum(r[f"k_{p}"] for r in pts if r["lxy_nom"] == lx)
                     / sum(r["k_or"] for r in pts if r["lxy_nom"] == lx), 2) for p in paths} for lx in lxys},
        or_over_best_single_path_pct_max=round(max(100 * (r["k_or"] / max(r[f"k_{p}"] for p in paths) - 1)
                                                   for r in pts if max(r[f"k_{p}"] for p in paths) > 0), 2),
        events_per_point=sorted({r["n"] for r in pts}),
        # largest 68% interval, in percentage points: to one side of a point, and in full width
        interval_max_pct={den: dict(one_side=round(100 * max(max(cp(r[k], r[nn])[1:]) for r in pts), 2),
                                    full_width=round(100 * max(sum(cp(r[k], r[nn])[1:]) for r in pts), 2))
                          for den, k, nn in (("all", "k_or", "n"), ("filt", "k_or_filt", "n_filt"))},
    )
    path = os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), "fig5_numbers.json")   # beside the table
    with open(path, "w") as f:
        json.dump(num, f, indent=1)
    print("wrote", path)


if __name__ == "__main__":
    main()
