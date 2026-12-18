"""2024-only versions of the era-conditions figures, redrawn from era_fingerprint_v2.npz (no EOS access), in the
style of era_fingerprint.py (fig_sqrts_pileup, fig_2024_maps): mplhep CMS style, FS_WIDE in-figure text, the
same colors and line styles per era, CMS Simulation label once per figure after all artists exist.
Usage: python -I figs_2024.py <era_fingerprint_v2.npz> <outdir>"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import mplhep as hep

H = np.load(sys.argv[1], allow_pickle=True)
OUT = sys.argv[2]
plt.style.use(hep.style.CMS)
plt.rcParams["savefig.bbox"] = "tight"
FS_WIDE = 22
plt.rcParams.update({"xtick.labelsize": 24, "ytick.labelsize": 24})  # >= 8 pt printed at the 160 mm AN text width
ECOL = {"2024": "#ff7f0e", "2018": "#000000"}
ELS = {"2024": "-.", "2018": "-"}
EE_ETA = np.round(np.arange(-3.0, 3.0001, 0.1), 2)
BP_ETA = np.round(np.arange(-2.4, 2.4001, 0.1), 2)
PHI = np.linspace(-np.pi, np.pi, 37)


def labels(axes, com):
    fig = axes[0].figure
    fig.canvas.draw()
    if fig.get_layout_engine() is not None:
        fig.set_layout_engine("none")
    for ax in axes:
        hep.cms.label(ax=ax, data=False, com=com)


def save(fig, name):
    path = os.path.join(OUT, f"{name}.pdf")
    fig.savefig(path)
    print("saved", path)


# ---- sqrt(s) and pileup, 2024 and 2018
fig, axes = plt.subplots(1, 2, figsize=(15, 5.8), layout="constrained")
ax = axes[0]
edges = H["sqrts_edges"]
for era in ("2024", "2018"):
    h = H[f"sqrts_{era}"]
    ax.stairs(h / h.sum(), edges / 1e3, color=ECOL[era], ls=ELS[era], lw=2.5,
              label=era if era != "2018" else "2018 (13 TeV)")
ax.set_xlabel(r"$\sqrt{s} = m_{\chi\bar{\chi}} / \sqrt{x_1 x_2}$  [TeV]")
ax.set_ylabel(f"Fraction of events / {np.diff(edges)[0]:.0f} GeV")
ax.set_yscale("log"); ax.set_ylim(1e-4, 20)
ax.legend(loc="upper center", fontsize=FS_WIDE, frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)
ax = axes[1]
edges = H["pu_edges"]
for era in ("2024", "2018"):
    h = H[f"pu_{era}"]
    ax.stairs(h / h.sum(), edges, color=ECOL[era], ls=ELS[era], lw=2.5, label=f"{era}: mean {float(H[f'pu_mean_{era}']):.1f}")
ax.set_xlabel("number of true pileup interactions"); ax.set_ylabel("Fraction of events")
ax.set_xlim(edges[0], edges[-1]); ax.set_ylim(0, None)
ax.legend(loc="upper right", fontsize=FS_WIDE)
axes[1].set_ylim(0, axes[1].get_ylim()[1] * 1.3)
labels(list(axes), "13 / 13.6 TeV")
save(fig, "era_sqrts_pileup_2024")
plt.close(fig)


# ---- the two detector maps of 2024
def panel(ax, z, xedges, cmap, vmin, vmax, mask_eta=None, obj="gen"):
    m = ax.pcolormesh(xedges, PHI, np.ma.masked_invalid(z.T), cmap=cmap, vmin=vmin, vmax=vmax,
                      edgecolors="face", linewidth=0)
    if mask_eta is not None:
        ax.axvspan(-mask_eta, mask_eta, color="0.85", hatch="//", ec="0.6", lw=0)
        ax.text(0, 0, "barrel\n(not shown)", ha="center", va="center", fontsize=FS_WIDE, color="0.3")
    ax.set_xlabel(rf"{obj} $\eta$"); ax.set_xlim(xedges[0], xedges[-1]); ax.set_ylim(-np.pi, np.pi)
    ax.set_ylabel(rf"{obj} $\phi$")
    return m


def tag(ax, text):
    # lower left: the upper left of the tracker map holds the first rectangle
    ax.text(0.03, 0.04, text, transform=ax.transAxes, ha="left", va="bottom", fontsize=FS_WIDE,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=3))


def box(ax, e0, e1, p0, p1, lab):
    ax.add_patch(Rectangle((e0, p0), e1 - e0, p1 - p0, fill=False, ec="white", lw=5, ls="-"))
    ax.add_patch(Rectangle((e0, p0), e1 - e0, p1 - p0, fill=False, ec="black", lw=2, ls="--"))
    if lab:
        ax.text(e0 + 0.05, p1 + 0.05, lab, ha="left", va="bottom", fontsize=FS_WIDE, color="black",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=1))


fig, axes = plt.subplots(1, 2, figsize=(16, 6), layout="constrained")
with np.errstate(invalid="ignore", divide="ignore"):
    ee = H["ee_dp_num_2024"] / H["ee_dp_den_2024"]
    bp = H["bp_lay_2024"] / H["bp_ntrk_2024"]
m = panel(axes[0], ee, EE_ETA, "viridis", 0.0, 1.0, 1.5, obj="dark-photon")
fig.colorbar(m, ax=axes[0], label=r"e/$\gamma$ efficiency per dark photon", pad=0.01)
tag(axes[0], "2024")
m = panel(axes[1], bp, BP_ETA, "viridis", 8, 16)
fig.colorbar(m, ax=axes[1], label="mean tracker layers with hits", pad=0.01)
tag(axes[1], "2024")
d = np.pi / 180
box(axes[1], -1.6, 0.0, -70 * d, -50 * d, "")
box(axes[1], -2.4, -1.4, 120 * d, np.pi, "")
box(axes[1], 1.4, 1.8, 160 * d, np.pi, "")
box(axes[1], 1.4, 1.8, -np.pi, -140 * d, "")
labels(list(axes), 13.6)
save(fig, "era_maps_2024")
plt.close(fig)
