"""2024 signal grid (ntuples made from MiniAOD) against 2018, for dark photons to two muons with both muons within
|eta| < 2.4, before the trigger and any LJ requirement (selection baseNoLj_noTrigger), against the
generated decay distance Lxy.

Figure 1 (lj_eff_vs_lxy_2024_vs_2018): efficiency per dark photon of a muon-type LJ with >= 2 muons
(selected PF muons plus the DSA muons left after the PF-DSA overlap removal) matched to it, at the
three points of the 2018 talk figure, both final states pooled. With --ratio, a
lower panel with 2024 / 2018.

Figure 2 (mulj_content_vs_lxy_2024_vs_2018): muon content of the muon-type LJs matched to such a dark
photon, for LJs with >= 2 muons (the ones the selection can use): all PF, PF and DSA, all DSA; fractions
of those LJs per Lxy bin, the twelve (M, m_Zd) points with M >= 200 GeV and both final states pooled with
equal weight per sample. The _of_all version divides by all matched LJs, single-muon ones included.
With --ratio, a lower panel with 2024 / 2018 of each fraction, where it is at least 2% in both years.

Samples: the middle lifetime of each point (2024: 100k events per sample there, 2k at the other
lifetimes; 2018: the same (M, m_Zd, ctau) sample of v10), all of its decays. Unweighted counts.

Generator filter: the 2018 samples hold only events whose four dark-photon leptons all have pT > 4 GeV and
|eta| < 2.4; the 2024 samples were generated without it, so the same cut is applied to the 2024 events here
(selection baseNoLj_noTrigger_genFilter). In 2018 it removes 0 of 421,888 events, so the 2018 tables stay
the unfiltered ones.

Inputs (TABLES_DIR, the run3_tables of the LPC run of 2026-12-15): counts_2024_genfilt.csv.gz,
handoff_2024_genfilt.csv.gz and handoff_2018.csv.gz;
the 2018 denominators from sidm/studies/vertexChi2/lj_vtx_eff/counts.csv.gz at e6b37ee0. The 2018
two-muon numerators of handoff_2018 equal that table's n_lj in every (sample, Lxy) cell.

    python make_fig_an.py OUTDIR TABLES_DIR [--ratio]     # --ratio adds the 2024 / 2018 lower panels
The 2018 inputs are read with git show from commit e6b37ee0 of the checkout that holds this file.
"""
import os
import subprocess
import sys
import types

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
from scipy.stats import beta

TAB = sys.argv[2]
REPO = subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True, check=True).stdout.strip()
STUDY = "sidm/studies/vertexChi2/lj_vtx_eff/"
OUT = sys.argv[1]
RATIO = "--ratio" in sys.argv[3:]
os.makedirs(OUT, exist_ok=True)
MIN_N = 100
MIN_FRAC = 0.02  # ratio panel of figure 2: drawn where the fraction is at least this in both years
SEL = {2018: "baseNoLj_noTrigger", 2024: "baseNoLj_noTrigger_genFilter"}
TAG = {2018: "", 2024: "_genfilt"}
KEY = [((200.0, 0.25), "#56B4E9", "o"), ((1000.0, 5.0), "#D55E00", "D"),
       ((1000.0, 0.25), "#0072B2", "v")]  # highest and lowest LJ efficiency of the grid, and (1000, 5) between
RLABEL = "2018 (13 TeV), 2024 (13.6 TeV)"
FILTER = r"Both years: all four leptons $p_T$ > 4 GeV, $|\eta|$ < 2.4"


def git_bytes(commit, path):
    return subprocess.run(["git", "-C", REPO, "show", f"{commit}:{path}"], capture_output=True,
                          check=True).stdout


common = types.ModuleType("lj_vtx_eff_common")
exec(git_bytes("e6b37ee0", STUDY + "lj_vtx_eff_common.py").decode(), common.__dict__)
LXY = common.LXY_BINS[:8]


def nmu(s):
    return 4 if str(s).startswith(">=") else int(s)


def counts(year):
    if year == 2018:
        path = os.path.join(OUT, "_counts_2018_e6b37ee0.csv.gz")
        with open(path, "wb") as f:
            f.write(git_bytes("e6b37ee0", STUDY + "counts.csv.gz"))
    else:
        path = os.path.join(TAB, f"counts_2024{TAG[2024]}.csv.gz")
    t = pd.read_csv(path, dtype={"in_acc": str})
    if year == 2018:
        os.remove(path)
    t = t[t.selection == SEL[year]]
    assert len(t), (year, SEL[year])
    return t[(t.in_acc == "1") & (t.m_med_GeV >= 200)]


def handoff(year):
    h = pd.read_csv(os.path.join(TAB, f"handoff_{year}{TAG[year]}.csv.gz"), dtype={"in_acc": str, "pfMu_n": str,
                                                                            "dsaMu_n": str})
    if "selection" in h:
        h = h[h.selection == SEL[year]]
        assert len(h), (year, SEL[year])
    h = h[(h.in_acc == "1") & (h.m_med_GeV >= 200)].copy()
    h["pf"] = h.pfMu_n.map(nmu)
    h["dsa"] = h.dsaMu_n.map(nmu)
    return h


C = {y: counts(y) for y in (2018, 2024)}
H = {y: handoff(y) for y in (2018, 2024)}

# middle lifetime of each (M, m_Zd): the 2024 sample with the most events
n24 = C[2024].groupby(["sample", "m_med_GeV", "m_Zd_GeV", "ctau_mm"]).n_genA.sum().reset_index()
mid = n24.loc[n24.groupby(["m_med_GeV", "m_Zd_GeV"]).n_genA.idxmax(), ["m_med_GeV", "m_Zd_GeV", "ctau_mm"]]
MID = set(map(tuple, mid.to_numpy()))
assert len(MID) == 12, MID
for y in (2018, 2024):
    keep = lambda t: t[[(m, z, c) in MID for m, z, c in zip(t.m_med_GeV, t.m_Zd_GeV, t.ctau_mm)]]
    C[y] = keep(C[y])
    H[y] = keep(H[y])
    assert C[y]["sample"].nunique() == 24 and H[y]["sample"].nunique() == 24, y


def cp(k, n):
    lo = np.where(k > 0, beta.ppf(0.16, k, n - k + 1), 0.0)
    hi = np.where(k < n, beta.ppf(0.84, k + 1, n - k), 1.0)
    return lo, hi


def centers(bins, first_lo):
    out = []
    for b in bins:
        lo, hi = (float(v) for v in b.strip("[)").split(","))
        out.append(np.sqrt(max(lo, first_lo) * hi))
    return np.array(out)


def plain(v, _):
    return f"{v:g}"


def axes():
    """Main panel and, with --ratio, the ratio panel below it (the same axes twice without it)"""
    if not RATIO:
        fig, ax = plt.subplots(figsize=(11, 7.2), layout="constrained")
        return fig, ax, ax
    fig, (ax, rx) = plt.subplots(2, 1, figsize=(11, 9.5), sharex=True, layout="constrained",
                                 gridspec_kw=dict(height_ratios=[3, 1.2]))
    return fig, ax, rx


def ratio_axis(rx, hi, ticks):
    rx.axhline(1, color="gray", lw=1)
    rx.set_ylim(0.8, hi)
    rx.set_yticks(ticks)
    rx.set_ylabel("2024 / 2018", fontsize=20)


def log_x(ax):
    ax.set_xscale("log")
    ax.set_xlim(0.03, 300)
    ax.xaxis.set_major_formatter(FuncFormatter(plain))
    ax.xaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
    ax.xaxis.set_minor_formatter(NullFormatter())


X = centers(LXY, 0.03)
XLAB = r"Generated $L_{xy}$ of the dark photon [cm]"
STYLE = {2018: dict(ls="--", filled=False), 2024: dict(ls="-", filled=True)}

# ---- figure 1: two-muon LJ efficiency per dark photon, three points, 2024 vs 2018
plt.style.use(hep.style.CMS)
fig, ax, rx = axes()
rows = []
for (M, z), col, mk in KEY:
    eff = {}
    for y in (2018, 2024):
        c = C[y][(C[y].m_med_GeV == M) & (C[y].m_Zd_GeV == z)]
        h = H[y][(H[y].m_med_GeV == M) & (H[y].m_Zd_GeV == z) & (H[y].pf + H[y].dsa >= 2)]
        n = c.groupby("lxy_bin").n_genA.sum().reindex(LXY).fillna(0).to_numpy()
        k = h.groupby("lxy_bin").n_lj.sum().reindex(LXY).fillna(0).to_numpy()
        assert (k <= n).all(), (M, z, y)
        ok = n >= MIN_N
        v = np.divide(k, n, out=np.full(len(n), np.nan), where=n > 0)
        v[~ok] = np.nan
        lo, hi = cp(k, np.maximum(n, 1))
        s = STYLE[y]
        ax.errorbar(X[ok], v[ok], yerr=[v[ok] - lo[ok], hi[ok] - v[ok]], color=col, marker=mk, ms=9, lw=2.2,
                    ls=s["ls"], capsize=0, mfc=col if s["filled"] else "white", mew=2,
                    label=f"M = {M:g} GeV, m$_{{Z_d}}$ = {z:g} GeV" if y == 2024 else None)
        eff[y] = (v, k, n)
        rows += [dict(year=y, M=M, mZd=z, lxy_bin=b, x=xx, eff=vv, k=kk, n=nn)
                 for b, xx, vv, kk, nn in zip(LXY, X, v, k, n)]
    (v18, k18, n18), (v24, k24, n24_) = eff[2018], eff[2024]
    r = v24 / v18
    err = r * np.sqrt((1 - v24) / np.maximum(k24, 1) + (1 - v18) / np.maximum(k18, 1))
    ok = np.isfinite(r)
    if RATIO:
        rx.errorbar(X[ok], r[ok], yerr=err[ok], color=col, marker=mk, ms=8, lw=2, ls="-", capsize=0)
ax.plot([], [], ls="--", marker="o", color="gray", mfc="white", mew=2, ms=9, lw=2.2, label="2018")
ax.plot([], [], ls="-", marker="o", color="gray", ms=9, lw=2.2, label="2024")
ax.set_ylim(0, 1.4)
ax.set_yticks(np.arange(0, 1.01, 0.2))
ax.set_ylabel(r"LJ with $\geq$2 $\mu$ per dark photon")
h_, l_ = ax.get_legend_handles_labels()
order = sorted(range(len(l_)), key=lambda i: not l_[i].startswith("M ="))  # points, then line styles
ax.legend([h_[i] for i in order], [l_[i] for i in order], loc="upper center", fontsize=15, ncol=2,
          frameon=True, facecolor="white", edgecolor="none", framealpha=0.92, handlelength=3)
ax.text(0.5, 0.75, FILTER, transform=ax.transAxes, ha="center", va="center", fontsize=14)
if RATIO:
    ratio_axis(rx, 1.3, [0.8, 0.9, 1.0, 1.1, 1.2])
rx.set_xlabel(XLAB)
log_x(rx)
hep.cms.label("", data=False, rlabel=RLABEL, ax=ax, fontsize=20)
for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}/lj_eff_vs_lxy_2024_vs_2018.{ext}", dpi=150)
pd.DataFrame(rows).to_csv(f"{OUT}/lj_eff_vs_lxy_2024_vs_2018_values.csv", index=False)
plt.close(fig)

# ---- figure 2: muon content of matched mu-type LJs with >= 2 muons, grid pooled with equal weight per sample
CATS = [("$\\geq$2 $\\mu$, all PF", lambda pf, d: (pf >= 2) & (d == 0), "#0072B2"),
        ("$\\geq$2 $\\mu$, PF + DSA", lambda pf, d: (pf >= 1) & (d >= 1), "#009E73"),
        ("$\\geq$2 $\\mu$, all DSA", lambda pf, d: (pf == 0) & (d >= 2), "#D55E00")]
SHORT = {CATS[0][0]: "All PF muons", CATS[1][0]: "PF + DSA muons", CATS[2][0]: "All DSA muons"}


def content(of_all):
    """Fractions of the matched LJs with >= 2 muons (default) or of all matched LJs (of_all)"""
    fig, ax, rx = axes()
    rows, frac = [], {}
    for y in (2018, 2024):
        h = H[y] if of_all else H[y][H[y].pf + H[y].dsa >= 2]
        h = h.copy()
        assert h["sample"].nunique() == 24
        h["w"] = h.n_lj / h.groupby("sample").n_lj.transform("sum")
        tot_w = h.groupby("lxy_bin").w.sum().reindex(LXY).fillna(0).to_numpy()
        tot_n = h.groupby("lxy_bin").n_lj.sum().reindex(LXY).fillna(0).to_numpy()
        ok = tot_n >= MIN_N
        s = STYLE[y]
        for lab, sel, col in CATS:
            m = sel(h.pf, h.dsa)
            per = h.assign(wk=h.w.where(m, 0.0), sw=h.w / h.n_lj).groupby(["sample", "lxy_bin"])
            fw = h[m].groupby("lxy_bin").w.sum().reindex(LXY).fillna(0).to_numpy()
            fn = h[m].groupby("lxy_bin").n_lj.sum().reindex(LXY).fillna(0).to_numpy()
            f = np.divide(fw, tot_w, out=np.full(len(LXY), np.nan), where=tot_w > 0)
            # binomial error of a weighted fraction: one weight sw per sample
            q = pd.DataFrame(dict(k=per.wk.sum(), n=per.w.sum(), sw=per.sw.first())).reset_index()
            q["f"] = q.lxy_bin.map(dict(zip(LXY, f)))
            q["v"] = q.sw * (q.k * (1 - q.f) ** 2 + (q.n - q.k) * q.f ** 2)
            e = np.sqrt(q.groupby("lxy_bin").v.sum().reindex(LXY).fillna(0).to_numpy()) / np.where(tot_w > 0, tot_w, 1)
            ax.errorbar(X[ok], f[ok], yerr=e[ok], color=col, marker="o", ms=9, lw=2.2, ls=s["ls"], capsize=0,
                        mfc=col if s["filled"] else "white", mew=2,
                        label=(lab if of_all else SHORT[lab]) if y == 2024 else None)
            frac[y, lab] = (np.where(ok, f, np.nan), e)
            rows += [dict(year=y, category=lab, lxy_bin=b, x=xx, fraction=ff, err=ee, n_lj=nn, n_lj_bin=tt)
                     for b, xx, ff, ee, nn, tt in zip(LXY, X, f, e, fn, tot_n)]
        if not of_all:
            cat_sum = pd.DataFrame(rows).query("year == @y").groupby("lxy_bin").fraction.sum()
            assert np.allclose(cat_sum.dropna(), 1.0), cat_sum
    for lab, _, col in CATS if RATIO else []:
        (f18, e18), (f24, e24) = frac[2018, lab], frac[2024, lab]
        ok = np.minimum(f18, f24) >= MIN_FRAC
        q = f24[ok] / f18[ok]
        rx.errorbar(X[ok], q, yerr=q * np.hypot(e18[ok] / f18[ok], e24[ok] / f24[ok]), color=col, marker="o",
                    ms=8, lw=2, ls="-", capsize=0)
    if RATIO:
        ratio_axis(rx, 1.6, [0.8, 1.0, 1.2, 1.4])
    ax.plot([], [], ls="--", marker="o", color="gray", mfc="white", mew=2, ms=9, lw=2.2, label="2018")
    ax.plot([], [], ls="-", marker="o", color="gray", ms=9, lw=2.2, label="2024")
    ax.set_ylim(0, 1.4)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel("Fraction of matched " + ("muon-type LJs" if of_all else r"LJs with $\geq$2 $\mu$"))
    rx.set_xlabel(XLAB)
    log_x(rx)
    h_, l_ = ax.get_legend_handles_labels()
    order = sorted(range(len(l_)), key=lambda i: l_[i].startswith("20"))
    ax.legend([h_[i] for i in order], [l_[i] for i in order], loc="upper center", fontsize=15, ncol=2,
              frameon=True, facecolor="white", edgecolor="none", framealpha=0.92, handlelength=3)
    ax.text(0.5, 0.75, FILTER, transform=ax.transAxes, ha="center", va="center", fontsize=14)
    hep.cms.label("", data=False, rlabel=RLABEL, ax=ax, fontsize=20)
    name = "mulj_content_vs_lxy_2024_vs_2018" + ("_of_all" if of_all else "")
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}", dpi=150)
    pd.DataFrame(rows).to_csv(f"{OUT}/{name}_values.csv", index=False)
    plt.close(fig)


content(of_all=False)
content(of_all=True)
print("wrote", OUT)
