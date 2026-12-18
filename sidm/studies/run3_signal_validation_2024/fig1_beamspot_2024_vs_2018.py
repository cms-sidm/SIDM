"""Generated primary vertex x, y, z of the 2024 signal against the 2018 signal.

Input: the npz of gen_read_2024_vs_2018.py (all events of the six points it reads, per year). The 2018
production smeared the vertex with fixed VtxSmeared parameters; the 2024 production reads the beam spot
from the conditions database. Each panel is normalised to unit area per year; the legend gives the mean
and standard deviation of the unbinned values. The 2018 jobs repeated one sequence of smeared vertices
(count_distinct_vertices.py): the z panel quotes how many distinct vertices the 2018 events hold, which sets
the precision of the 2018 spread. The numbers are also written to fig1_numbers.json, beside this builder.

Usage: python -I fig1_beamspot_2024_vs_2018.py <gen_2024_vs_2018.npz> <distinct_vertices.json> <outdir>
"""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style2024 as S  # noqa: E402  # pylint: disable=wrong-import-position

H = np.load(sys.argv[1])
with open(sys.argv[2]) as f:
    DV = json.load(f)
OUT = sys.argv[3]
YEARS = ("2018", "2024")
KEYS = [f"{c}_{m}" for c in ("4Mu", "2Mu2E") for m in (200, 500, 800)]
WIDTH = 15.0
FS = S.min_fs(WIDTH)
# (axis key, axis title, unit scale to display, display range, bins merged)
PANELS = [("x", r"generated vertex $x$  [$\mu$m]", 1e4, (40, 360), 4),
          ("y", r"generated vertex $y$  [$\mu$m]", 1e4, (-250, 550), 8),
          ("z", r"generated vertex $z$  [cm]", 1.0, (-15, 15), 2)]


def total(year, what):
    return sum(H[f"{year}_{k}_{what}"] for k in KEYS)


numbers = {}
for year in YEARS:
    n = float(total(year, "n"))
    numbers[year] = {"events": int(n)}
    for c in "xyz":
        mu = float(total(year, f"vtx{c}_sum")) / n
        sd = float(np.sqrt(float(total(year, f"vtx{c}_sum2")) / n - mu ** 2))
        numbers[year][f"{c}_mean_cm"], numbers[year][f"{c}_std_cm"] = mu, sd
        h = total(year, f"vtx{c}")
        numbers[year][f"{c}_outside_axis"] = int(n - h.sum())
    assert DV[year]["events"] == numbers[year]["events"], "distinct-vertex count is of other events"
    numbers[year].update({k: DV[year][k] for k in ("distinct_vertices", "z_std_cm_distinct_vertices",
                                                    "z_std_stat_error_cm")})

S.set_style()
fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 6.2), layout="constrained")
for ax, (c, title, scale, xr, merge) in zip(axes, PANELS):
    edges = H[f"vtx{c}_edges"][::merge] * scale
    for year in YEARS:
        h = total(year, f"vtx{c}")
        h = h[: (len(h) // merge) * merge].reshape(-1, merge).sum(axis=1)
        mu, sd = numbers[year][f"{c}_mean_cm"] * scale, numbers[year][f"{c}_std_cm"] * scale
        unit = r"$\mu$m" if scale > 1 else "cm"
        lab = f"{year}: {mu:.0f} $\\pm$ {sd:.0f} {unit}" if scale > 1 else f"{year}: {mu:.2f} $\\pm$ {sd:.2f} {unit}"
        ax.stairs(h / h.sum(), edges[: len(h) + 1], color=S.ECOL[year], ls=S.ELS[year], lw=2.5, label=lab)
    ax.set_xlabel(title)
    ax.set_xlim(*xr)
    ax.set_ylim(0, ax.get_ylim()[1] * (1.75 if c == "z" else 1.45))
    ax.xaxis.set_major_locator(MaxNLocator(5))
    if c == "z":   # one more row: the number of distinct 2018 vertices behind the 2018 spread
        ax.plot([], [], color="none", label=f"2018: {DV['2018']['distinct_vertices']} distinct vertices")
    ax.legend(loc="upper center", fontsize=FS, handlelength=1.6, title="mean $\\pm$ std. dev.", title_fontsize=FS,
              **S.LEG)
axes[0].set_ylabel("Fraction of events")
S.labels(axes, S.RLABEL_BOTH, every_panel=False)
S.save(fig, OUT, "fig1_beamspot_2024_vs_2018")
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig1_numbers.json"), "w") as f:   # beside the builder
    json.dump(numbers, f, indent=1)
print(json.dumps(numbers, indent=1))
