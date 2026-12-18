"""2024-only version of the proper-ctau pull figure (ctau_all_samples.py --production v2, figure_pulls),
drawn from v2_census/results/ctau_v2.csv restricted to era 2024. Same style: mplhep CMS, 10 x 7.5 in,
step histograms, unit Gaussian, CMS Simulation label placed after the layout is drawn (an_style logic).

Usage: python fig_ctau_pull_2024.py <ctau_v2.csv> <outdir>
  ctau_v2.csv: sidm/studies/run3_signal_validation/v2_census/results/ctau_v2.csv of branch run3-signal-validation"""
import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep

CSV = sys.argv[1]
OUT = os.path.join(sys.argv[2], "run3_ctau_pull_2024.pdf")
plt.style.use(hep.style.CMS); plt.rcParams["savefig.bbox"] = "tight"
LEG = dict(frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)

rows = [r for r in csv.DictReader(open(CSV)) if r["era"] == "2024"]
assert len(rows) == 180, len(rows)
big = [r for r in rows if int(r["n_events"]) == 100000]; small = [r for r in rows if int(r["n_events"]) == 2000]
assert len(big) == 36 and len(small) == 144

def st(sel):
    p = np.array([float(r["pull"]) for r in sel])
    return p, p.mean(), p.std(ddof=1) / np.sqrt(len(p)), np.sqrt((p ** 2).mean())

fig, ax = plt.subplots(figsize=(10, 7.5), layout="constrained")
edges = np.linspace(-5, 5, 21)
for sel, col, ls, lab in [(rows, "#ff7f0e", "-", "all 180 samples"),
                          (small, "#2ca02c", "-", "144 samples of 2000 events"),
                          (big, "#1f77b4", "-", "36 samples of 100,000 events")]:
    p, m, e, rms = st(sel)
    ax.hist(p, bins=edges, histtype="step", lw=2.2, color=col, ls=ls,
            label=rf"{lab}: mean {m:+.2f} $\pm$ {e:.2f}, rms {rms:.2f}")
xx = np.linspace(edges[0], edges[-1], 300)
ax.plot(xx, len(rows) * np.diff(edges)[0] * np.exp(-0.5 * xx ** 2) / np.sqrt(2 * np.pi), "k--", lw=1.8,
        label="unit Gaussian (180 samples)")
ax.set_xlabel(r"pull of the proper $c\tau$: (measured $-$ nominal) / stat. error")
ax.set_ylabel("samples / 0.5")
ax.set_xlim(edges[0], edges[-1]); ax.set_ylim(0, ax.get_ylim()[1] * 1.75)
ax.legend(loc="upper left", fontsize=16, title="2024 signal samples", title_fontsize=16, **LEG)
fig.canvas.draw(); fig.set_layout_engine("none")
hep.cms.label(ax=ax, data=False, com=13.6)
fig.savefig(OUT)
print("saved", OUT)
for lab, sel in [("all", rows), ("2000", small), ("100k", big)]:
    p, m, e, rms = st(sel); print(lab, len(sel), f"mean {m:+.3f} +- {e:.3f} rms {rms:.3f}")
