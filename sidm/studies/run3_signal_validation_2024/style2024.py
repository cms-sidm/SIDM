"""The 2024 Run 3 validation figures of AN-23-107 follow the AN figure conventions of
`truth_kinematics_forAN/an_style.py` (mplhep CMS style, CMS Simulation label placed once after every artist
exists, vector PDF). This module adds only what those figures need beyond it:

- the AN text width, 160 mm = 6.3 in: a figure W inches wide prints at 6.3 / W of its design size, and
  min_fs(W) gives the smallest design font size of in-figure text (legends, annotations, in-panel numbers)
  that prints at >= 8 pt (min_fs(W, placed=f) for a figure placed at f times the text width);
- the year/energy label on the right ("2018 (13 TeV), 2024 (13.6 TeV)"), as in the 2024 figures of the AN's
  Secs. 2.4-2.5 and App. A.6-A.7, in place of an_style's com= label, which takes one energy;
- the era colors and line styles of those figures (2018 black solid, 2024 orange dash-dot);
- a PNG next to each PDF, for review.
"""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mplhep as hep  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "truth_kinematics_forAN"))
import an_style  # noqa: E402  # pylint: disable=import-error,wrong-import-position

TEXT_WIDTH_IN = 6.3
RLABEL_BOTH = "2018 (13 TeV), 2024 (13.6 TeV)"
RLABEL_2024 = "2024 (13.6 TeV)"
ECOL = {"2024": "#ff7f0e", "2018": "#000000"}
ELS = {"2024": "-", "2018": "--"}       # as run3_lj_eff_2024_vs_2018: 2018 dashed, 2024 solid
# opaque legend backing; the mplhep style sets frameon=False, so framealpha alone does nothing
LEG = dict(frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)

set_style = an_style.set_style


def min_fs(width_in, pt=8.0, margin_in=0.5, placed=1.0):
    """Smallest design font size that prints at `pt` when the figure is placed at `placed` times the AN text
    width. The saved figure can come out up to `margin_in` wider than the design width (tight bounding box),
    which would shrink it further at placement, so that margin is included."""
    return math.ceil(pt * (width_in + margin_in) / (TEXT_WIDTH_IN * placed))


def labels(axes, rlabel, every_panel=True, fontsize=None):
    """an_style.cms_sim_labels with a right label instead of com=: called once per figure, after every
    panel, legend and colorbar exists; draws the canvas and freezes the layout, then labels.
    every_panel=False: "CMS Simulation" on the first panel and the right label on the last only, for
    side-by-side panels too narrow to hold both on each."""
    axes = list(axes)
    fig = axes[0].figure
    fig.canvas.draw()
    if fig.get_layout_engine() is not None:
        fig.set_layout_engine("none")
    kw = {} if fontsize is None else dict(fontsize=fontsize)
    if every_panel or len(axes) == 1:
        for ax in axes:
            hep.cms.label("", data=False, rlabel=rlabel, ax=ax, **kw)
        return
    hep.cms.label("", data=False, rlabel="", ax=axes[0], **kw)
    hep.label.exp_label(exp="", llabel="", rlabel=rlabel, ax=axes[-1], **kw)   # right label only


def save(fig, outdir, name, dpi=150):
    """Vector PDF for the AN (as an_style.save) and a PNG for review, side by side."""
    os.makedirs(outdir, exist_ok=True)
    for ext in ("pdf", "png"):
        path = os.path.join(outdir, f"{name}.{ext}")
        fig.savefig(path, dpi=dpi)
        print("saved", path)
