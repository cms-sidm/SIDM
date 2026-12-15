"""Count tables of the LJ and vertex efficiencies from vtxLjEff_signal_2018, and the checks.

    python sidm/studies/vertexChi2/lj_vtx_eff/lj_vtx_eff_tables.py LJEFF_DIR OUT [COUNTS_LXY]

LJEFF_DIR holds the merged per-sample .coffea outputs of vtxLjEff_signal_2018 (unweighted, so
every number is a raw count). COUNTS_LXY is vtx_outcome_lxy_dr/counts_lxy.csv (default: that
file in this repository), the reference of the closure check. Writes to OUT:

  counts.csv.gz  one row per (sample, selection, acceptance flag, generated Lxy bin, generated
                 daughter dR bin, softer-daughter pT bin) with any entry:
                 n_genA, n_genA_matched: generated dark photons to muons with two children,
                   all and those with a mu-type LJ of any muon count within dR < 0.4;
                 n_lj_no_vertex, n_lj_chi2_ge5, n_lj_pass, n_lj_other: mu-type LJs with >= 2
                   muons matched to such a dark photon (the dark photon's bins), by vertex
                   outcome. LJs without a matched dark photon are the rows with acceptance
                   "no match".
  checks.txt     closure (base_ljDisplacementIso_cosAlpha against counts_lxy.csv, and the input
                 events against outcome_by_sample.csv next to it), denominator
                 (generated dark photons against events passing baseNoLj_noTrigger) and
                 nesting, per (sample, acceptance, Lxy, dR, softer-pT) cell of counts.csv.gz:
                 the dark photons of base_ljDisplacementIso_cosAlpha and of baseNoLj, all and
                 matched, within those of baseNoLj_noTrigger (raises otherwise); the LJs within
                 the matched dark photons of the same selection (raises in baseNoLj_noTrigger
                 and baseNoLj; base_ljDisplacementIso_cosAlpha's exceptions are listed);
                 and, reported only, the cells where base_ljDisplacementIso_cosAlpha holds
                 more dark photons than baseNoLj (not nested: base_ljDisplacementIso_cosAlpha
                 has no "DT + CSC hits > 3" on the PF muons).
  checks_closure.csv, checks_closure_gen_dr.csv, checks_denominator.csv  the per-sample numbers
                 of the closures (the second against vtxGenDr_signal_2018, counts_gen_dr.csv.gz,
                 which ran with the corrected dR_outer as this production did) and of the
                 denominator check.
"""
import glob
import os
import sys
from pathlib import Path

import coffea.util
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
IN, OUT = sys.argv[1], sys.argv[2]
COUNTS_LXY = sys.argv[3] if len(sys.argv) > 3 else str(HERE.parent / "vtx_outcome_lxy_dr" /
                                                       "counts_lxy.csv")
os.makedirs(OUT, exist_ok=True)

SELS = ("baseNoLj_noTrigger", "baseNoLj", "base_ljDisplacementIso_cosAlpha")
REF = "base_ljDisplacementIso_cosAlpha"
H_GEN = "genA_toMu_muLjMatch_lxy_dR_softPt_acc"
H_NCH = "genA_toMu_nChildren"
H_LJ = "mu_lj_vtxOutcome_muonN_genA_lxy_dR_softPt_acc"
# vtx_chi2 axis [-1.5, -0.5, 0, 5], flow view: underflow, two no-vertex bins, pass, overflow
VTX_EDGES = [-1.5, -0.5, 0, 5]
OUTCOMES = {"n_lj_other": [0], "n_lj_no_vertex": [1, 2], "n_lj_pass": [3], "n_lj_chi2_ge5": [4]}
MUON_N_EDGES = [1, 2, 3, 11]
MU_GE2 = [2, 3, 4]      # muonN axis, flow view
# axis order after the channel is selected, and the edges of the axes without flow bins
GEN_AXES = ("matched_mu_lj", "genA_lxy", "genA_mumu_dR", "genA_soft_mu_pt", "genA_mu_in_acc")
LJ_AXES = ("vtx_chi2", "mu_lj_muonN", "genA_lxy", "genA_mumu_dR", "genA_soft_mu_pt",
           "genA_mu_in_acc")
NOFLOW_EDGES = {(H_GEN, "matched_mu_lj"): [0, 1, 2], (H_GEN, "genA_mu_in_acc"): [0, 1, 2],
                (H_LJ, "genA_mu_in_acc"): [-1, 0, 1, 2]}
N_DAUGHTER_A = {"4Mu": 2, "2Mu2E": 1}


def _num(s):
    return float(s.replace("GeV", "").replace("mm", "").replace("p", "."))


def parse(name):
    """4Mu_100GeV_1p2GeV_9p6mm -> ("4Mu", 100.0, 1.2, 9.6); "p" is the decimal point."""
    fs, m, ma, ct = name.split("_")
    return fs, _num(m), _num(ma), _num(ct)


def flow_labels(edges):
    """Underflow, in-range bins and overflow."""
    return ([f"< {edges[0]:g}"] + [f"[{a:g}, {b:g})" for a, b in zip(edges[:-1], edges[1:])]
            + [f">= {edges[-1]:g}"])


def as_int(a, what):
    """Unweighted histograms hold integer counts; refuse anything else."""
    r = np.rint(a)
    if not np.allclose(a, r, rtol=0, atol=1e-6):
        raise ValueError(f"{what}: non-integer counts, are these weighted histograms?")
    return r.astype(np.int64)


def check_axes(H, what):
    """The flow indices used below assume: the axes in the order of GEN_AXES and LJ_AXES, the
    same Lxy, dR and softer-pT edges in both histograms (the LJ rows of a cell are those of the
    dark-photon rows), the vtx_chi2 and muon-count edges of OUTCOMES and MU_GE2, and the
    acceptance and match axes without flow bins."""
    for hn, names in ((H_GEN, GEN_AXES), (H_LJ, LJ_AXES)):
        got = tuple(a.name for a in H[hn].axes if a.name != "channel")
        if got != names:
            raise ValueError(f"{what} {hn}: axes {got}, expected {names}")
    for a in ("genA_lxy", "genA_mumu_dR", "genA_soft_mu_pt"):
        if not np.array_equal(H[H_GEN].axes[a].edges, H[H_LJ].axes[a].edges):
            raise ValueError(f"{what}: {a} edges differ between {H_GEN} and {H_LJ}")
    for hn, a, edges, flow in ([(H_LJ, "vtx_chi2", VTX_EDGES, True),
                                (H_LJ, "mu_lj_muonN", MUON_N_EDGES, True)]
                               + [(hn, a, e, False) for (hn, a), e in NOFLOW_EDGES.items()]):
        ax = H[hn].axes[a]
        if not np.array_equal(ax.edges, edges) or (ax.extent > ax.size) != flow:
            raise ValueError(f"{what} {hn} {a}: edges {ax.edges.tolist()}, flow bins "
                             f"{ax.extent - ax.size}; expected {edges}, flow {flow}")


def channel_values(h, ch, what):
    return as_int(h[{"channel": ch}].values(flow=True), what)


def events_passing(cutflows, ch):
    """Unweighted events passing every cut of a channel, from the sample's cutflow."""
    return int(list(cutflows[ch].rows.values())[-1]["raw"])


rows, closure, denom = [], [], []
ref = pd.read_csv(COUNTS_LXY)
ref = ref[ref.selection == REF].set_index(["sample", "lxy_bin"])
ref_bs = pd.read_csv(Path(COUNTS_LXY).parent / "outcome_by_sample.csv")
ref_evts = dict(zip(ref_bs[ref_bs.selection == REF]["sample"], ref_bs[ref_bs.selection == REF].n_evts_new))
files = sorted(glob.glob(f"{IN}/*.coffea"))
for f in files:
    n = os.path.basename(f)[:-len(".coffea")]
    o = coffea.util.load(f)["out"][n]
    H = o["hists"]
    fs, m, ma, ct = parse(n)
    check_axes(H, n)
    ax = H[H_GEN].axes
    lab = {"lxy": flow_labels(ax["genA_lxy"].edges), "dr": flow_labels(ax["genA_mumu_dR"].edges),
           "pt": flow_labels(ax["genA_soft_mu_pt"].edges)}
    for ch in SELS:
        g = channel_values(H[H_GEN], ch, f"{n} {ch} {H_GEN}")   # (matched, lxy, dr, pt, acc)
        lj = channel_values(H[H_LJ], ch, f"{n} {ch} {H_LJ}")    # (vtx, muonN, lxy, dr, pt, acc)
        lj2 = lj[:, MU_GE2].sum(axis=1)                           # (vtx, lxy, dr, pt, acc)
        oc = {k: lj2[idx].sum(axis=0) for k, idx in OUTCOMES.items()}
        n_all, n_m = g.sum(axis=0), g[1]
        # acceptance axes: gen histogram (0, 1); LJ histogram (-1 = no match, 0, 1)
        for ia, acc in ((0, "0"), (1, "1")):
            ja = ia + 1
            nz = np.argwhere((n_all[..., ia] > 0) | (sum(v[..., ja] for v in oc.values()) > 0))
            for i, j, k in nz:
                rows.append(dict(sample=n, final_state=fs, m_med_GeV=m, m_Zd_GeV=ma,
                                 ctau_mm=ct, selection=ch, in_acc=acc, lxy_bin=lab["lxy"][i],
                                 gen_dr_bin=lab["dr"][j], soft_pt_bin=lab["pt"][k],
                                 n_genA=int(n_all[i, j, k, ia]),
                                 n_genA_matched=int(n_m[i, j, k, ia]),
                                 **{c: int(v[i, j, k, ja]) for c, v in oc.items()}))
        nm = {c: int(v[..., 0].sum()) for c, v in oc.items()}
        if sum(nm.values()):
            rows.append(dict(sample=n, final_state=fs, m_med_GeV=m, m_Zd_GeV=ma, ctau_mm=ct,
                             selection=ch, in_acc="no match", lxy_bin="", gen_dr_bin="",
                             soft_pt_bin="", n_genA=0, n_genA_matched=0, **nm))
        if ch == REF:
            # (lxy) incl. flow; unmatched LJs are in the Lxy underflow, "< 0" as in counts_lxy
            by_lxy = {c: v.sum(axis=(1, 2, 3)) for c, v in oc.items()}
            for i, ll in enumerate(lab["lxy"]):
                new = {c[5:]: int(by_lxy[c][i]) for c in OUTCOMES}
                key = (n, ll)
                old = ref.loc[key] if key in ref.index else None
                closure.append(dict(sample=n, lxy_bin=ll, **{f"new_{c}": v for c, v in new.items()},
                                    **{f"ref_{c}": (int(old[f"n_{c}"]) if old is not None else 0)
                                       for c in new}))
        if ch == "baseNoLj_noTrigger":
            nch = as_int(H[H_NCH][{"channel": ch}].values(flow=True), f"{n} {H_NCH}")
            n_evt = events_passing(o["cutflow"], ch)
            denom.append(dict(sample=n, final_state=fs, n_events=n_evt,
                              n_evts_input=int(o["metadata"]["n_evts"]),
                              n_evts_input_ref=int(ref_evts.get(n, -1)),
                              n_genA_toMu=int(nch.sum()), n_genA_toMu_2children=int(nch[3:].sum()),
                              n_genA_hist=int(n_all.sum()),
                              expected=n_evt * N_DAUGHTER_A[fs]))

T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/counts.csv.gz", index=False)
C = pd.DataFrame(closure)
for c in ("no_vertex", "chi2_ge5", "pass", "other"):
    C[f"diff_{c}"] = C[f"new_{c}"] - C[f"ref_{c}"]
C.to_csv(f"{OUT}/checks_closure.csv", index=False)
D = pd.DataFrame(denom)
D["ratio"] = D.n_genA_toMu / D.expected
D.to_csv(f"{OUT}/checks_denominator.csv", index=False, float_format="%.6g")

dcols = [f"diff_{c}" for c in ("no_vertex", "chi2_ge5", "pass", "other")]

# Second reference: vtxGenDr_signal_2018 (counts_gen_dr.csv.gz next to counts_lxy.csv), run with
# dR_outer as corrected in PR #65 like this production, in its coarse Lxy bins.
COARSE = {"< 0": "< 0", "[0, 0.1)": "[0, 1)", "[0.1, 0.3)": "[0, 1)", "[0.3, 1)": "[0, 1)",
          "[1, 3)": "[1, 10)", "[3, 10)": "[1, 10)", "[10, 30)": "[10, 100)",
          "[30, 100)": "[10, 100)", "[100, 300)": "[100, 1000)", "[300, 1000)": "[100, 1000)",
          ">= 1000": ">= 1000"}
OC = ["no_vertex", "chi2_ge5", "pass", "other"]
g2 = pd.read_csv(Path(COUNTS_LXY).parent / "counts_gen_dr.csv.gz")
g2 = g2[g2.selection == REF].groupby(["sample", "lxy_bin"])[[f"n_{c}" for c in OC]].sum()
C2 = C.assign(lxy_bin=C.lxy_bin.map(COARSE)).groupby(["sample", "lxy_bin"])[
    [f"new_{c}" for c in OC]].sum()
C2 = C2.join(g2, how="outer").fillna(0).astype(int)
C2 = C2[C2.index.get_level_values(0).isin(C["sample"].unique())]
for c in OC:
    C2[f"diff_{c}"] = C2[f"new_{c}"] - C2[f"n_{c}"]
C2.reset_index().to_csv(f"{OUT}/checks_closure_gen_dr.csv", index=False)
per2 = C2[[f"diff_{c}" for c in OC]].abs().sum(axis=1).groupby(level=0).sum()
per = C.groupby("sample")[dcols].apply(lambda x: x.abs().to_numpy().sum())
ref_samples = set(ref.index.get_level_values(0))
lines = [f"inputs: {len(files)} samples",
         "",
         f"Closure ({REF}, mu-type LJs with >= 2 muons, by generated Lxy bin incl. '< 0' and overflow,",
         "against counts_lxy.csv):",
         f"  samples compared {C['sample'].nunique()}, missing from reference "
         f"{len(set(C['sample']) - ref_samples)}, exact {int((per == 0).sum())}, differing {int((per > 0).sum())}",
         f"  total |difference| over all bins and outcomes {int(per.sum())} of "
         f"{int(C[[f'ref_{c}' for c in ('no_vertex', 'chi2_ge5', 'pass', 'other')]].to_numpy().sum())} LJs"]
for s, v in per[per > 0].items():
    x = C[(C['sample'] == s) & (C[dcols].abs().sum(axis=1) > 0)]
    for _, r in x.iterrows():
        lines.append(f"    {s} {r.lxy_bin}: " + ", ".join(f"{c[5:]} {r[c]:+d}" for c in dcols if r[c]))
diff_evts = D[D.n_evts_input != D.n_evts_input_ref]
lines.append(f"  input events differing from vtxLxyDr_signal_2018 (outcome_by_sample.csv): {len(diff_evts)} samples")
lines += [f"    {r['sample']}: {r.n_evts_input} here, {r.n_evts_input_ref} there" for _, r in diff_evts.iterrows()]
lines += ["", "Closure against vtxGenDr_signal_2018 (counts_gen_dr.csv.gz, corrected dR_outer), coarse "
          "Lxy bins:",
          f"  samples {len(per2)}, exact {int((per2 == 0).sum())}, differing {int((per2 > 0).sum())}, "
          f"total |difference| {int(per2.sum())} of {int(C2[[f'n_{c}' for c in OC]].to_numpy().sum())} LJs"]
lines += [f"    {s_}: |difference| {int(v)}" for s_, v in per2[per2 > 0].items()]
lines += ["",
          "Denominator (baseNoLj_noTrigger): generated dark photons to muons against events passing",
          "times 2 (4Mu) or 1 (2Mu2E):"]
for fs, g in D.groupby("final_state"):
    lines.append(f"  {fs}: samples {len(g)}, sum genA {int(g.n_genA_toMu.sum())}, sum expected "
                 f"{int(g.expected.sum())}, ratio {g.n_genA_toMu.sum() / g.expected.sum():.6f}, "
                 f"per-sample ratio min {g.ratio.min():.6f} max {g.ratio.max():.6f}; with two children "
                 f"{int(g.n_genA_toMu_2children.sum())} (histogram total {int(g.n_genA_hist.sum())})")

# Nesting of the selections, per (sample, acceptance, Lxy, dR, softer-pT) cell of counts.csv.gz
DEN, MID = "baseNoLj_noTrigger", "baseNoLj"
T["n_lj"] = T[list(OUTCOMES)].sum(axis=1)
P = T[T.in_acc != "no match"].pivot_table(
    index=["sample", "in_acc", "lxy_bin", "gen_dr_bin", "soft_pt_bin"], columns="selection",
    values=["n_genA", "n_genA_matched", "n_lj"], aggfunc="sum", fill_value=0)


def excess(q1, s1, q2, s2):
    """Cells where q1 of selection s1 exceeds q2 of selection s2, and the summed excess."""
    d = P[(q1, s1)] - P[(q2, s2)]
    return d[d > 0]


lines += ["", f"Nesting, per (sample, acceptance, Lxy, dR, softer-pT) cell ({len(P)} cells):"]
for sub in (REF, MID):
    for q in ("n_genA", "n_genA_matched"):
        x = excess(q, sub, q, DEN)
        lines.append(f"  {q} of {sub} <= that of {DEN}: cells exceeding {len(x)}")
        if len(x):
            raise ValueError(f"{q} of {sub} exceeds {DEN} in {len(x)} cells:\n{x.head(20)}")
lines.append("  mu-type LJs with >= 2 muons (all outcomes) <= matched dark photons, same selection "
             f"and cell (raises in {DEN} and {MID}):")
for sel in SELS:
    x = excess("n_lj", sel, "n_genA_matched", sel)
    lines.append(f"    {sel}: cells exceeding {len(x)}, excess {int(x.sum())} LJs")
    lines += [f"      {' '.join(map(str, k))}: n_lj {int(P.loc[k, ('n_lj', sel)])}, matched dark "
              f"photons {int(P.loc[k, ('n_genA_matched', sel)])}" for k in x.index]
    if len(x) and sel != REF:
        raise ValueError(f"{sel}: LJs exceed the matched dark photons in {len(x)} cells:\n{x.head(20)}")
lines.append("    (an LJ excess is a dark photon matched by two LJs: each LJ takes its nearest "
             "dark photon within dR < 0.4)")
lines.append(f"  {REF} against {MID}, reported only: not nested, {REF} has no \"DT + CSC hits > 3\" "
             "on the PF muons:")
for q in ("n_genA", "n_genA_matched"):
    x = excess(q, REF, q, MID)
    tot = int(P[(q, MID)].sum())
    lines.append(f"    {q}: cells where {REF} exceeds {len(x)}, excess {int(x.sum())} "
                 f"({100 * x.sum() / tot:+.3g} % of {MID}'s {tot}); totals {int(P[(q, REF)].sum())} against {tot}")
lines += ["", "Vertex outcome: a NaN vtx_chi2 would fill the overflow of the vtx_chi2 axis (hist puts NaN "
          "there), so n_lj_chi2_ge5 holds",
          "chi2 >= 5 and any NaN together; the merged outputs cannot separate them."]
Path(f"{OUT}/checks.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
