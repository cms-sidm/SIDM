"""Count tables of an_v3/make_fig_an.py, from lj_vtx_eff_tables.py of e6b37ee0
(sidm/studies/vertexChi2/lj_vtx_eff/), changed where this run differs from vtxLjEff_signal_2018:
one channel (baseNoLj_noTrigger), so the closures against vtxLxyDr / vtxGenDr and the nesting of
the three selections are dropped; the vertex-outcome histogram may be absent (2024: the
SIDMNANO inputs have no dimuon-vertex tables), and then the n_lj_* columns and the "no match"
rows of counts are left out; the lj_muons table of the PF/DSA content is added.

    python tables.py MERGED_DIR OUT TAG [REF_DENOM]

MERGED_DIR holds <sample>.coffea, one per sample (unweighted). Writes to OUT:
  counts_TAG.csv.gz             as counts.csv.gz of e6b37ee0, baseNoLj_noTrigger only
  lj_muons_TAG.csv.gz           one row per (sample, final_state, m_med_GeV, m_Zd_GeV, ctau_mm,
                                in_acc, lxy_bin, pfMu_n, dsaMu_n) with n_lj > 0; LJs without a
                                matched dark photon have in_acc "no match" and lxy_bin ""
  checks_denominator_TAG.csv    the denominator check per sample (as checks_denominator.csv)
  checks_lj_muons_TAG.csv       check 2, if the vertex-outcome histogram is present
  checks_TAG.txt                summary
REF_DENOM: checks_denominator.csv of e6b37ee0, for n_evts_input_ref (2018); -1 otherwise.
"""
import glob
import os
import sys
from pathlib import Path

import coffea.util
import numpy as np
import pandas as pd

IN, OUT, TAG = sys.argv[1], sys.argv[2], sys.argv[3]
REF_DENOM = sys.argv[4] if len(sys.argv) > 4 else None
os.makedirs(OUT, exist_ok=True)

SELS = (os.environ.get("CHANNEL", "baseNoLj_noTrigger"),)   # generator-filtered: CHANNEL=baseNoLj_noTrigger_genFilter
H_GEN = "genA_toMu_muLjMatch_lxy_dR_softPt_acc"
H_NCH = "genA_toMu_nChildren"
H_LJ = "mu_lj_vtxOutcome_muonN_genA_lxy_dR_softPt_acc"
H_PD = "mu_lj_pfMuN_dsaMuN_genA_lxy_acc"
VTX_EDGES = [-1.5, -0.5, 0, 5]
OUTCOMES = {"n_lj_other": [0], "n_lj_no_vertex": [1, 2], "n_lj_pass": [3], "n_lj_chi2_ge5": [4]}
MUON_N_EDGES = [1, 2, 3, 11]
MU_GE2 = [2, 3, 4]
GEN_AXES = ("matched_mu_lj", "genA_lxy", "genA_mumu_dR", "genA_soft_mu_pt", "genA_mu_in_acc")
LJ_AXES = ("vtx_chi2", "mu_lj_muonN", "genA_lxy", "genA_mumu_dR", "genA_soft_mu_pt",
           "genA_mu_in_acc")
PD_AXES = ("pfMu_n", "dsaMu_n", "genA_lxy", "genA_mu_in_acc")
NOFLOW_EDGES = {(H_GEN, "matched_mu_lj"): [0, 1, 2], (H_GEN, "genA_mu_in_acc"): [0, 1, 2],
                (H_LJ, "genA_mu_in_acc"): [-1, 0, 1, 2], (H_PD, "genA_mu_in_acc"): [-1, 0, 1, 2]}
N_DAUGHTER_A = {"4Mu": 2, "2Mu2E": 1}


def _num(s):
    return float(s.replace("GeV", "").replace("mm", "").replace("p", "."))


def parse(name):
    """4Mu_100GeV_1p2GeV_9p6mm -> ("4Mu", 100.0, 1.2, 9.6); "p" is the decimal point."""
    fs, m, ma, ct = name.split("_")
    return fs, _num(m), _num(ma), _num(ct)


def flow_labels(edges):
    return ([f"< {edges[0]:g}"] + [f"[{a:g}, {b:g})" for a, b in zip(edges[:-1], edges[1:])]
            + [f">= {edges[-1]:g}"])


def int_labels(ax):
    """Integer axis with both flow bins: "< lo", each value, ">= hi"."""
    lo, hi = int(ax.edges[0]), int(ax.edges[-1])
    return [f"< {lo}"] + [str(v) for v in range(lo, hi)] + [f">= {hi}"]


def as_int(a, what):
    r = np.rint(a)
    if not np.allclose(a, r, rtol=0, atol=1e-6):
        raise ValueError(f"{what}: non-integer counts, are these weighted histograms?")
    return r.astype(np.int64)


def check_axes(H, what, has_lj):
    hs = [(H_GEN, GEN_AXES), (H_PD, PD_AXES)] + ([(H_LJ, LJ_AXES)] if has_lj else [])
    for hn, names in hs:
        got = tuple(a.name for a in H[hn].axes if a.name != "channel")
        if got != names:
            raise ValueError(f"{what} {hn}: axes {got}, expected {names}")
    for other in [H_PD] + ([H_LJ] if has_lj else []):
        for a in (("genA_lxy",) if other == H_PD else ("genA_lxy", "genA_mumu_dR", "genA_soft_mu_pt")):
            if not np.array_equal(H[H_GEN].axes[a].edges, H[other].axes[a].edges):
                raise ValueError(f"{what}: {a} edges differ between {H_GEN} and {other}")
    checks = [(hn, a, e, False) for (hn, a), e in NOFLOW_EDGES.items() if has_lj or hn != H_LJ]
    if has_lj:
        checks += [(H_LJ, "vtx_chi2", VTX_EDGES, True), (H_LJ, "mu_lj_muonN", MUON_N_EDGES, True)]
    checks += [(H_PD, "pfMu_n", [0, 1, 2, 3, 4], True), (H_PD, "dsaMu_n", [0, 1, 2, 3, 4], True)]
    for hn, a, edges, flow in checks:
        ax = H[hn].axes[a]
        if not np.array_equal(ax.edges, edges) or (ax.extent > ax.size) != flow:
            raise ValueError(f"{what} {hn} {a}: edges {ax.edges.tolist()}, flow bins "
                             f"{ax.extent - ax.size}; expected {edges}, flow {flow}")


def channel_values(h, ch, what):
    return as_int(h[{"channel": ch}].values(flow=True), what)


def events_passing(cutflows, ch):
    return int(list(cutflows[ch].rows.values())[-1]["raw"])


ref_evts = {}
if REF_DENOM:
    r = pd.read_csv(REF_DENOM)
    ref_evts = dict(zip(r["sample"], r.n_evts_input))

rows, hrows, denom, hcheck = [], [], [], []
files = sorted(glob.glob(f"{IN}/*.coffea"))
has_lj_all = set()
for f in files:
    n = os.path.basename(f)[:-len(".coffea")]
    o = coffea.util.load(f)["out"][n]
    H = o["hists"]
    has_lj = H_LJ in H
    has_lj_all.add(has_lj)
    fs, m, ma, ct = parse(n)
    check_axes(H, n, has_lj)
    ax = H[H_GEN].axes
    lab = {"lxy": flow_labels(ax["genA_lxy"].edges), "dr": flow_labels(ax["genA_mumu_dR"].edges),
           "pt": flow_labels(ax["genA_soft_mu_pt"].edges)}
    meta = dict(sample=n, final_state=fs, m_med_GeV=m, m_Zd_GeV=ma, ctau_mm=ct)
    for ch in SELS:
        g = channel_values(H[H_GEN], ch, f"{n} {ch} {H_GEN}")   # (matched, lxy, dr, pt, acc)
        n_all, n_m = g.sum(axis=0), g[1]
        if has_lj:
            lj = channel_values(H[H_LJ], ch, f"{n} {ch} {H_LJ}")    # (vtx, muonN, lxy, dr, pt, acc)
            lj2 = lj[:, MU_GE2].sum(axis=1)
            oc = {k: lj2[idx].sum(axis=0) for k, idx in OUTCOMES.items()}
        for ia, acc in ((0, "0"), (1, "1")):
            ja = ia + 1
            sel = n_all[..., ia] > 0
            if has_lj:
                sel = sel | (sum(v[..., ja] for v in oc.values()) > 0)
            for i, j, k in np.argwhere(sel):
                row = dict(**meta, selection=ch, in_acc=acc, lxy_bin=lab["lxy"][i],
                           gen_dr_bin=lab["dr"][j], soft_pt_bin=lab["pt"][k],
                           n_genA=int(n_all[i, j, k, ia]), n_genA_matched=int(n_m[i, j, k, ia]))
                if has_lj:
                    row.update({c: int(v[i, j, k, ja]) for c, v in oc.items()})
                rows.append(row)
        if has_lj:
            nm = {c: int(v[..., 0].sum()) for c, v in oc.items()}
            if sum(nm.values()):
                rows.append(dict(**meta, selection=ch, in_acc="no match", lxy_bin="", gen_dr_bin="",
                                 soft_pt_bin="", n_genA=0, n_genA_matched=0, **nm))

        # lj_muons: PF / DSA content of every mu-type LJ
        pdh = H[H_PD]
        pd_v = channel_values(pdh, ch, f"{n} {ch} {H_PD}")          # (pf, dsa, lxy, acc)
        pf_lab, dsa_lab = int_labels(pdh.axes["pfMu_n"]), int_labels(pdh.axes["dsaMu_n"])
        nomatch = pd_v[..., 0]
        if nomatch[:, :, 1:].sum():
            raise ValueError(f"{n}: LJs with acceptance -1 outside the Lxy underflow "
                             f"({int(nomatch[:, :, 1:].sum())}): matched dark photons with < 2 children")
        if pd_v[:, :, 0, 1:].sum():
            raise ValueError(f"{n}: matched LJs in the Lxy underflow")
        for a, j in (("no match", 0), ("0", 1), ("1", 2)):
            for p, d, i in np.argwhere(pd_v[..., j] > 0):
                hrows.append(dict(**meta, in_acc=a, lxy_bin="" if j == 0 else lab["lxy"][i],
                                  pfMu_n=pf_lab[p], dsaMu_n=dsa_lab[d], n_lj=int(pd_v[p, d, i, j])))
        if has_lj:
            # check 2: n_lj over (pf, dsa) against the vertex histogram over its other axes
            a1 = pd_v.sum(axis=(0, 1))                                   # (lxy, acc)
            a2 = lj.sum(axis=(0, 1, 3, 4))                               # (lxy, acc)
            for i in range(a1.shape[0]):
                for j, a in enumerate(("no match", "0", "1")):
                    if a1[i, j] or a2[i, j]:
                        hcheck.append(dict(sample=n, in_acc=a, lxy_bin=lab["lxy"][i],
                                           n_lj_content=int(a1[i, j]), n_lj_vtx_hist=int(a2[i, j])))

        nch = as_int(H[H_NCH][{"channel": ch}].values(flow=True), f"{n} {H_NCH}")
        n_evt = events_passing(o["cutflow"], ch)
        denom.append(dict(sample=n, final_state=fs, n_events=n_evt,
                          n_evts_input=int(o["metadata"]["n_evts"]),
                          n_evts_input_ref=int(ref_evts.get(n, -1)),
                          n_genA_toMu=int(nch.sum()), n_genA_toMu_2children=int(nch[3:].sum()),
                          n_genA_hist=int(n_all.sum()),
                          expected=n_evt * N_DAUGHTER_A[fs]))

T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/counts_{TAG}.csv.gz", index=False)
HO = pd.DataFrame(hrows)
HO.to_csv(f"{OUT}/lj_muons_{TAG}.csv.gz", index=False)
D = pd.DataFrame(denom)
D["ratio"] = D.n_genA_toMu / D.expected
D.to_csv(f"{OUT}/checks_denominator_{TAG}.csv", index=False, float_format="%.6g")

lines = [f"inputs: {len(files)} samples; vertex-outcome histogram present: {sorted(has_lj_all)}",
         "", f"Denominator ({SELS[0]}): generated dark photons to muons against events passing",
         "times 2 (4Mu) or 1 (2Mu2E):"]
for fs, g in D.groupby("final_state"):
    lines.append(f"  {fs}: samples {len(g)}, sum genA {int(g.n_genA_toMu.sum())}, sum expected "
                 f"{int(g.expected.sum())}, ratio {g.n_genA_toMu.sum() / g.expected.sum():.6f}, "
                 f"per-sample ratio min {g.ratio.min():.6f} max {g.ratio.max():.6f}; with two children "
                 f"{int(g.n_genA_toMu_2children.sum())} (histogram total {int(g.n_genA_hist.sum())})")
lines.append(f"  input events: {int(D.n_evts_input.sum())} in {len(D)} samples")
if REF_DENOM:
    d = D[D.n_evts_input != D.n_evts_input_ref]
    lines.append(f"  input events differing from the reference: {len(d)} samples")
    lines += [f"    {r['sample']}: {r.n_evts_input} here, {r.n_evts_input_ref} there" for _, r in d.iterrows()]
if has_lj_all == {True}:
    T["n_lj"] = T[list(OUTCOMES)].sum(axis=1)
    P = T[T.in_acc != "no match"]
    x = P[P.n_lj > P.n_genA_matched]
    lines.append(f"  mu-type LJs with >= 2 muons <= matched dark photons, per cell: cells exceeding {len(x)}")
    if len(x):
        raise ValueError(f"LJs exceed the matched dark photons in {len(x)} cells:\n{x.head(20)}")
    C = pd.DataFrame(hcheck)
    C["diff"] = C.n_lj_content - C.n_lj_vtx_hist
    C.to_csv(f"{OUT}/checks_lj_muons_{TAG}.csv", index=False)
    lines += ["", "lj_muons closure (check 2): per (sample, in_acc, lxy_bin), n_lj over pfMu_n and dsaMu_n "
              f"against {H_LJ} over its other axes:",
              f"  rows {len(C)}, differing {int((C['diff'] != 0).sum())}, LJs {int(C.n_lj_vtx_hist.sum())} "
              f"(lj_muons {int(C.n_lj_content.sum())})"]
lines.append(f"  lj_muons total LJs {int(HO.n_lj.sum())}, no match {int(HO[HO.in_acc == 'no match'].n_lj.sum())}")
Path(f"{OUT}/checks_{TAG}.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
