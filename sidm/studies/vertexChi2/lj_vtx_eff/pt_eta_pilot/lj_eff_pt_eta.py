"""Does the dark photon's pT explain the mass dependence of eps_any at 30-100 cm?

eps_any: generated dark photons to muons matched to a mu-type LJ of any muon count within
dR < 0.4, over all of them. The histogram has no muon count, so this is not eps_LJ of
lj_vtx_eff_figures.py, which counts only LJs with >= 2 muons.

    python sidm/studies/vertexChi2/lj_vtx_eff/pt_eta_pilot/lj_eff_pt_eta.py COUNTS OUT CHUNK...

At m_Zd = 1.2 GeV and generated dR [0.02, 0.05), eps_any in baseNoLj_noTrigger is about 0.97 at
10-30 cm for every M but falls at 30-100 cm from M 200 to M 1000, also inside every softer-muon
pT bin. A heavier mediator gives faster dark photons. This script reads
genA_toMu_muLjMatch_lxy_dR_softPt_acc_pt_absEta (collection lj_vtx_eff_pt_eta) from local runs
of six 4Mu samples at m_Zd = 1.2 GeV (M 200: 24, 48 mm; M 500: 9.6, 19 mm; M 1000: 4.8, 9.6 mm;
channel baseNoLj_noTrigger, unweighted), one CHUNK .coffea per file list, summed per sample.
The chunks come from the file lists of vtxLjEff_signal_2018 (36 lists of up to 10 files for
these samples, census skip list left out), run from the repository root as

    python condor/run_sidm_chunk.py --sample SAMPLE --filelist LIST --output CHUNK \\
        --channels baseNoLj_noTrigger --hist-collections lj_vtx_eff_pt_eta --corrections none \\
        --unweighted-hist --selections-cfg configs/selections_vtxLjEff.yaml --chunksize 50000

COUNTS is lj_vtx_eff/counts.csv.gz. Writes to OUT:

  closure.txt      summed over the dark photon's pT and |eta| (flow bins included), the counts
                   of every sample against the baseNoLj_noTrigger rows of COUNTS, cell by cell
                   (raises on any difference).
  eff_pt_eta.csv   eps_any per (Lxy bin, M, dark-photon pT bin, |eta| bin), and
  eff_softpt_pt.csv  per (Lxy bin, M, softer-muon pT bin, dark-photon pT bin): both daughters
                   within |eta| < 2.4, dR [0.02, 0.05), Lxy [10, 30) and [30, 100), lifetimes
                   summed (the lifetime does not change the efficiency at fixed Lxy).
  tests.csv        chi2 of one common eps_any across M per cell (lj_vtx_eff_common.test: MIN_N
                   and the expected-count rule), per Lxy bin and cell definition.
  pt_eta.txt       the summary: the tables, the tests, the share of dark photons in cells that
                   M 200 and M 1000 share, eps_any against pT at fixed M, and M 1000's eps_any
                   predicted from M 200's efficiency map in the shared cells.

Fixing the dark photon's pT and |eta| leaves the M dependence at 30-100 cm in place (pt_eta.txt).
Still free at fixed (pT, |eta|), and not tested here: the harder muon's pT inside the wide dR and
softer-pT bins, the decay's longitudinal position, and the other dark photon of the event.
"""
import os
import pathlib
import sys
from collections import defaultdict

import coffea.util
import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[5]))   # repository root
from sidm.studies.vertexChi2.lj_vtx_eff.lj_vtx_eff_common import (  # pylint: disable=wrong-import-position
    MIN_EXP, MIN_N, homogeneity, summary, test)

COUNTS, OUT, CHUNKS = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(OUT, exist_ok=True)
SEL = "baseNoLj_noTrigger"
H = "genA_toMu_muLjMatch_lxy_dR_softPt_acc_pt_absEta"
AXES = ("matched_mu_lj", "genA_lxy", "genA_mumu_dR", "genA_soft_mu_pt", "genA_mu_in_acc",
        "genA_pt", "genA_abs_eta")
DR, LXY = "[0.02, 0.05)", ["[10, 30)", "[30, 100)"]
CELL = ["in_acc", "lxy_bin", "gen_dr_bin", "soft_pt_bin"]


def flow_labels(edges):
    """Underflow, in-range bins and overflow, as lj_vtx_eff_tables.py labels them."""
    return ([f"< {edges[0]:g}"] + [f"[{a:g}, {b:g})" for a, b in zip(edges[:-1], edges[1:])]
            + [f">= {edges[-1]:g}"])


def mass(sample):
    """4Mu_200GeV_1p2GeV_24p0mm -> 200."""
    return int(float(sample.split("_")[1][:-3].replace("p", ".")))


# sum the chunks per sample
hists = defaultdict(lambda: None)
n_chunks = defaultdict(int)
for f in CHUNKS:
    for s, o in coffea.util.load(f)["out"].items():
        h = o["hists"][H]
        hists[s] = h if hists[s] is None else hists[s] + h
        n_chunks[s] += 1

rows = []
for s, h in sorted(hists.items()):
    if tuple(a.name for a in h.axes if a.name != "channel") != AXES:
        raise ValueError(f"{s}: axes {[a.name for a in h.axes]}")
    v = h[{"channel": SEL}].values(flow=True)
    if not np.array_equal(v, np.rint(v)):
        raise ValueError(f"{s}: non-integer counts, are these weighted histograms?")
    v = v.astype(np.int64)
    lab = {a: flow_labels(h.axes[a].edges) for a in AXES[1:4] + AXES[5:]}
    for idx in np.argwhere(v.sum(axis=0) > 0):
        i, j, k, a, p, e = idx
        rows.append(dict(sample=s, m_med_GeV=mass(s), in_acc=str(a), lxy_bin=lab["genA_lxy"][i],
                         gen_dr_bin=lab["genA_mumu_dR"][j], soft_pt_bin=lab["genA_soft_mu_pt"][k],
                         genA_pt_bin=lab["genA_pt"][p], genA_abs_eta_bin=lab["genA_abs_eta"][e],
                         n_genA=int(v[:, i, j, k, a, p, e].sum()), n_genA_matched=int(v[1, i, j, k, a, p, e])))
P = pd.DataFrame(rows)

# closure: summed over pT and |eta|, against counts.csv.gz
C = pd.read_csv(COUNTS, dtype={"in_acc": str})
C = C[(C.selection == SEL) & C["sample"].isin(hists) & (C.in_acc != "no match")]
q = ["n_genA", "n_genA_matched"]
J = (P.groupby(["sample"] + CELL)[q].sum()
     .join(C.set_index(["sample"] + CELL)[q], how="outer", rsuffix="_counts").fillna(0).astype(int))
bad = J[(J.n_genA != J.n_genA_counts) | (J.n_genA_matched != J.n_genA_matched_counts)]
clo = [f"Closure, summed over the dark photon's pT and |eta| (flow included), against the {SEL} rows of",
       "counts.csv.gz, per (sample, acceptance, Lxy, dR, softer-pT) cell:"]
clo += [f"  {s}: {n_chunks[s]} file lists, cells {len(J.loc[s])}, dark photons {int(J.loc[s].n_genA.sum())}"
        f" (counts.csv.gz {int(J.loc[s].n_genA_counts.sum())}), matched {int(J.loc[s].n_genA_matched.sum())}"
        f" ({int(J.loc[s].n_genA_matched_counts.sum())})" for s in sorted(hists)]
clo.append(f"  cells differing: {len(bad)}")
pathlib.Path(f"{OUT}/closure.txt").write_text("\n".join(clo) + "\n")
print("\n".join(clo))
if len(bad):
    raise ValueError(f"closure fails in {len(bad)} cells:\n{bad.head(20)}")

# tables
S = P[(P.in_acc == "1") & (P.gen_dr_bin == DR) & P.lxy_bin.isin(LXY)]
PT_ORDER = {b: i for i, b in enumerate(flow_labels(hists[next(iter(hists))].axes["genA_pt"].edges))}


def _edge(label):
    """Lower edge of a bin label, for sorting ("< 0" first, ">= x" last)."""
    if label.startswith("<"):
        return -np.inf
    if label.startswith(">="):
        return np.inf
    return float(label[1:].split(",")[0])


def eff_table(keys):
    t = S.groupby(keys)[q].sum().reset_index()
    t["eps_any"] = t.n_genA_matched / t.n_genA
    t["eps_any_err"] = np.sqrt(t.eps_any * (1 - t.eps_any) / t.n_genA)
    return t.sort_values(keys, key=lambda c: c if pd.api.types.is_numeric_dtype(c) else
                         c.map(_edge)).reset_index(drop=True)


T1 = eff_table(["lxy_bin", "m_med_GeV", "genA_pt_bin", "genA_abs_eta_bin"])
T2 = eff_table(["lxy_bin", "m_med_GeV", "soft_pt_bin", "genA_pt_bin"])
T0 = eff_table(["lxy_bin", "m_med_GeV"])
Tpt = eff_table(["lxy_bin", "m_med_GeV", "genA_pt_bin"])
Tsoft = eff_table(["lxy_bin", "m_med_GeV", "soft_pt_bin"])
fmt = {"float_format": "%.6g", "index": False}
T1.to_csv(f"{OUT}/eff_pt_eta.csv", **fmt)
T2.to_csv(f"{OUT}/eff_softpt_pt.csv", **fmt)

# tests across M
CELLS = {"none (Lxy bin only)": [], "softer-muon pT": ["soft_pt_bin"],
         "dark-photon pT": ["genA_pt_bin"], "dark-photon pT, |eta|": ["genA_pt_bin", "genA_abs_eta_bin"],
         "softer-muon pT, dark-photon pT": ["soft_pt_bin", "genA_pt_bin"]}
tests, shares = [], []
for name, keys in CELLS.items():
    c = test(S, ["lxy_bin"] + keys, "m_med_GeV", "n_genA_matched", "n_genA").assign(eff="eps_any")
    sm = summary(c, ["lxy_bin", "eff"])
    sm.insert(0, "cells_def", name)
    tests.append(sm)
    # share of each M's dark photons in cells where M 200 and M 1000 both have >= MIN_N
    g = S.groupby(["lxy_bin"] + keys + ["m_med_GeV"]).n_genA.sum().unstack("m_med_GeV", fill_value=0)
    both = (g[200] >= MIN_N) & (g[1000] >= MIN_N)
    for lx in LXY:
        x = g.xs(lx, level="lxy_bin") if keys else g.loc[[lx]]
        b = both.xs(lx, level="lxy_bin") if keys else both.loc[[lx]]
        shares.append(dict(cells_def=name, lxy_bin=lx, cells_shared=int(b.sum()),
                           **{f"share_M{m}": float(x.loc[b, m].sum() / x[m].sum()) for m in x.columns}))
TS = pd.concat(tests)
TS.to_csv(f"{OUT}/tests.csv", **fmt)
SH = pd.DataFrame(shares)

# M 200's efficiency map applied to M 1000's (and M 500's) distribution, in shared cells
pred = []
for name, keys in list(CELLS.items())[1:]:
    g = S.groupby(["lxy_bin"] + keys + ["m_med_GeV"])[q].sum().unstack("m_med_GeV", fill_value=0)
    for lx in LXY:
        x = g.xs(lx, level="lxy_bin")
        for m in (500, 1000):
            ok = (x[("n_genA", 200)] >= MIN_N) & (x[("n_genA", m)] >= MIN_N)
            e200 = x.loc[ok, ("n_genA_matched", 200)] / x.loc[ok, ("n_genA", 200)]
            n_m = x.loc[ok, ("n_genA", m)]
            obs = x.loc[ok, ("n_genA_matched", m)].sum() / n_m.sum()
            exp = (e200 * n_m).sum() / n_m.sum()
            obs200 = x.loc[ok, ("n_genA_matched", 200)].sum() / x.loc[ok, ("n_genA", 200)].sum()
            pred.append(dict(cells_def=name, lxy_bin=lx, M=m, cells=int(ok.sum()),
                             share_of_M=float(n_m.sum() / x[("n_genA", m)].sum()),
                             eps_M200_shared=obs200, eps_M_observed=obs, eps_M_from_M200_map=exp,
                             eps_M_err=float(np.sqrt(obs * (1 - obs) / n_m.sum()))))
PR = pd.DataFrame(pred)

# eps_any against the dark photon's pT at fixed M, 30-100 cm: homogeneity across pT bins and the
# sign of a weighted straight-line slope in the bin index
trend = []
for (lx, m), x in Tpt[Tpt.n_genA >= MIN_N].groupby(["lxy_bin", "m_med_GeV"]):
    chi2, ndf, min_exp = homogeneity(x.n_genA_matched.to_numpy(float), x.n_genA.to_numpy(float))
    i = x.genA_pt_bin.map(PT_ORDER).to_numpy(float)
    w = 1 / np.maximum(x.eps_any_err.to_numpy(), 1e-4) ** 2
    slope = np.polyfit(i, x.eps_any.to_numpy(), 1, w=np.sqrt(w))[0] if len(x) > 1 else np.nan
    trend.append(dict(lxy_bin=lx, M=m, pt_bins=len(x), chi2=chi2, ndf=ndf, min_expected=min_exp,
                      slope_per_bin=slope))
TR = pd.DataFrame(trend)


def block(title, df, cols=None):
    d = df if cols is None else df[cols]
    return ["", title] + ["  " + l for l in d.to_string(index=False, float_format="%.4f").splitlines()]


EC = ["n_genA", "n_genA_matched", "eps_any", "eps_any_err"]
lines = [f"eps_any in {SEL}, both daughters within |eta| < 2.4, generated dR {DR}, m_Zd = 1.2 GeV, 4Mu,",
         "lifetimes summed per M (M 200: 24, 48 mm; M 500: 9.6, 19 mm; M 1000: 4.8, 9.6 mm).",
         f"Tests: chi2 of one common eps_any across M per cell, groups need >= {MIN_N} dark photons, cells "
         f"need every group to expect >= {MIN_EXP} passes and failures",
         "(_minN: the first rule alone). Closure against counts.csv.gz: exact (closure.txt)."]
lines += block("eps_any per M:", T0, ["lxy_bin", "m_med_GeV"] + EC)
lines += block("eps_any per M and softer-muon pT bin:", Tsoft, ["lxy_bin", "m_med_GeV", "soft_pt_bin"] + EC)
lines += block("eps_any per M and dark-photon pT bin:", Tpt, ["lxy_bin", "m_med_GeV", "genA_pt_bin"] + EC)
lines += block("eps_any per M, dark-photon pT bin and |eta| bin (eff_pt_eta.csv):", T1)
lines += block("eps_any per M, softer-muon pT bin and dark-photon pT bin (eff_softpt_pt.csv):", T2)
lines += block("Common eps_any across M per cell (tests.csv):", TS,
               ["cells_def", "lxy_bin", "cells_minN", "ndf_minN", "chi2_ndf_minN", "p_value_minN",
                "cells_used", "ndf", "chi2_ndf", "p_value"])
lines += block(f"Share of each M's dark photons in cells where M 200 and M 1000 both have >= {MIN_N}:", SH)
lines += block("M 200's efficiency map applied to M 500's and M 1000's dark photons, cells where both have "
               f">= {MIN_N}:", PR)
lines += block("eps_any against the dark photon's pT at fixed M (bins with >= "
               f"{MIN_N}): chi2 of a constant across pT bins, weighted slope per pT bin:", TR)
pathlib.Path(f"{OUT}/pt_eta.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
