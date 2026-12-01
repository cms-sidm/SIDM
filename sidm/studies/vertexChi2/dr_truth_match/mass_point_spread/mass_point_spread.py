"""Spread of the no-vertex fraction between the nine (M, m_Zd) points at generated Lxy 10-100 cm and
generated dR 0.02-0.05, standardised to a common mix of cell variables.

usage: python mass_point_spread.py RECORDS_DIR COUNTS_CSV OUT_DIR [LJ_TABLE]

RECORDS_DIR holds job_*.parquet (group area: vertexChi2_fit_failure_inputs/question_b/records/),
the slim_mid.py records of the 90 samples of the nine points (2Mu2E and 4Mu, five lifetimes each;
condor jobs of submit.sub over the manifests/ next to this script): gen-matched mu-type LJs,
selection base_ljDisplacementIso_cosAlpha, 10 <= Lxy < 100 cm, generated dR in [0.01, 0.1) by
either definition. COUNTS_CSV is counts_gen_dr.csv.gz of the vertexChi2 outcome tables
(question_b/counts_gen_dr.csv.gz), against which the records close. Population: gen_dr_ref (the
histogram's dR of the matched dark photon's children, hists.mu_lj_gen_a_mumu_dr) in [0.02, 0.05),
as the counts table bins it. LJ_TABLE, if given, is where the per-LJ table with the cell
variables is written (parquet, read by independent_check.py and decay_length_control.py).

Direct standardisation to a common mix: W_c = share of cell c in the points of a group pooled,
over the cells populated in every point of the group (kept = pooled share of those cells);
f_p = sum_c W_c f_pc. var_p = sum_c W_c^2 F_c (1 - F_c) / n_pc with F_c the pooled rate (variance
under homogeneity); chi2 = sum_p (f_p - fbar)^2 / var_p, fbar = inverse-variance mean; rms =
unweighted rms of f_p. Also the indirect (leave-one-point-out) remainder f_p - sum_c n_pc
F_c^(-p) / n_p over all cells with a leave-one-out rate, and its chi2 with the binomial variance of
k_p. Groups: all nine points, m_Zd = 1.2 GeV (six), m_Zd = 1.2 GeV at M >= 200 GeV (four), m_Zd =
5 GeV (three).

Positive controls: one point is reweighted in one cell variable (exponential in the variable, or
the PF+DSA share for the pair kind), and the shift of its standardised fraction, relative to the
mean shift of the other eight, is compared without and with that variable fixed.

Writes to OUT_DIR: closure.csv (per sample, counts table against records), steps.csv (chi2, rms,
spread, kept per group and step), points.csv (standardised fraction and remainder per point),
controls.csv, composition.csv (share and rate per point and cell), log.txt (the printed summary).
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))  # lj_distance.py
sys.path.insert(1, os.path.join(HERE, "..", "fit_failure", "aodsim", "vertex_fit"))  # cross_test.py
import lj_distance as L  # noqa: E402
from cross_test import circles  # noqa: E402

RECORDS, COUNTS, OUT = sys.argv[1:4]
LJ_TABLE = sys.argv[4] if len(sys.argv) > 4 else None
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(20261118)
LOG = []
pd.set_option("display.width", 250, "display.max_columns", 60, "display.max_rows", 500)


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


fs = sorted(glob.glob(os.path.join(RECORDS, "job_*.parquet")))
MUF = ["type", "idx", "pt", "eta", "phi", "charge", "vx", "vy", "vz", "innerVx", "innerVy", "innerVz",
       "innerPt", "innerEta", "innerPhi", "isGlobal", "isStandalone"]
COLS = (["sample", "chunk", "gen_a_lxy", "gen_dr_ref", "vtx_chi2", "n_mu", "d1_pt", "d1_eta", "d1_phi",
         "d2_pt", "d2_eta", "d2_phi"] + [f"m{i}_{f}" for i in (0, 1) for f in MUF])
D = pd.concat([pd.read_parquet(f, columns=COLS) for f in fs], ignore_index=True)
say("files", len(fs), "records", len(D), "samples", D["sample"].nunique())
# chunks processed: the manifests of the finished jobs (a job writes its output only when it ends)
done_jobs = [int(os.path.basename(f)[4:-8]) for f in fs]
man = pd.concat([pd.read_csv(os.path.join(HERE, f"manifests/job_{k}.txt"), sep=" ", header=None,
                             names=["sample", "chunk", "fl"]).assign(job=k) for k in range(55)])
man["done"] = man.job.isin(done_jobs)
cov = man.groupby("sample").agg(chunks=("done", "size"), chunks_done=("done", "sum"))
say(f"jobs finished {len(done_jobs)} of 55: {sorted(done_jobs)}; chunks done {int(man.done.sum())} of {len(man)}; "
    f"samples with all chunks {int((cov.chunks == cov.chunks_done).sum())}, with none {int((cov.chunks_done == 0).sum())}")
p = D["sample"].str.split("_")
D["fs"] = p.str[0]
D["mass"] = p.str[1].str.replace("GeV", "").astype(int)
D["mzd"] = p.str[2].str.replace("GeV", "").str.replace("p", ".").astype(float)
D["ctau"] = p.str[3].str.replace("mm", "").str.replace("p", ".").astype(float)
D["nv"] = (D.vtx_chi2 < 0).astype(int)
dphi = np.mod(D.d1_phi - D.d2_phi + np.pi, 2 * np.pi) - np.pi
D["gdr"] = np.hypot(D.d1_eta - D.d2_eta, dphi)
D["point"] = D.mass.astype(str) + "/" + D.mzd.map(lambda x: f"{x:g}")

# ---------------------------------------------------------------- closure against the counts
G = pd.read_csv(COUNTS)
G = G[(G.selection == "base_ljDisplacementIso_cosAlpha") & (G.lxy_bin == "[10, 100)")
      & (G.gen_dr_bin == "[0.02, 0.05)")].copy()
G["n"] = G[["n_no_vertex", "n_chi2_ge5", "n_pass", "n_other"]].sum(axis=1)
cnt = G.groupby("sample")[["n", "n_no_vertex"]].sum()
X = D[(D.gen_dr_ref >= 0.02) & (D.gen_dr_ref < 0.05) & (D.gen_a_lxy >= 10) & (D.gen_a_lxy < 100)]
rec = X.groupby("sample").agg(n_rec=("nv", "size"), nv_rec=("nv", "sum"))
cl = cnt.join(rec, how="outer").fillna(0)
cl = cl[cl.index.isin(D["sample"].unique()) | (cl.n > 0)]
cl["point"] = [f"{int(s.split('_')[1][:-3])}/{float(s.split('_')[2][:-3].replace('p', '.')):g}" for s in cl.index]
cl.to_csv(f"{OUT}/closure.csv", float_format="%.6g")
cp = cl.groupby("point")[["n", "n_no_vertex", "n_rec", "nv_rec"]].sum()
cp["f_counts"] = cp.n_no_vertex / cp.n
cp["f_rec"] = cp.nv_rec / cp.n_rec
say("closure per point (counts table vs records, 10-100 cm, gen dR [0.02, 0.05) by the histogram's definition):\n"
    + cp.round(4).to_string())
cl = cl.join(cov, how="left")
full = cl[cl.chunks == cl.chunks_done]
bad = full[(full.n != full.n_rec) | (full.n_no_vertex != full.nv_rec)]
say(f"samples with all chunks processed: {len(full)}; of those with a count difference: {len(bad)}\n" + bad.to_string())
say(f"complete samples: counts {int(full.n.sum())} LJs / {int(full.n_no_vertex.sum())} no vertex; records "
    f"{int(full.n_rec.sum())} / {int(full.nv_rec.sum())}")
cp["z_rate"] = (cp.f_rec - cp.f_counts) / np.sqrt(cp.f_counts * (1 - cp.f_counts) / cp.n_rec)
say("rate of the processed subset against the full counts, per point (z = binomial on the subset):\n"
    + cp[["n", "n_rec", "f_counts", "f_rec", "z_rate"]].round(4).to_string())
NINE = ["100/1.2", "150/1.2", "200/1.2", "500/1.2", "800/1.2", "1000/1.2", "500/5", "800/5", "1000/5"]
c9 = cl[cl.point.isin(NINE)]
short = c9[(c9.n != c9.n_rec) | (c9.n_no_vertex != c9.nv_rec)]
say(f"nine points: {len(c9)} samples with records or counts, {int((c9.n > 0).sum())} with LJs in the window; "
    f"{len(short)} differ, holding {int((short.n - short.n_rec).sum())} of the {int(c9.n.sum())} LJs of the counts table")
for a, b in (("n", "n_no_vertex"), ("n_rec", "nv_rec")):
    q = cp.loc[NINE]; f_ = q[b] / q[a]; f0 = q[b].sum() / q[a].sum()
    say(f"raw chi2 of the nine rates against one common rate, {'counts table' if a == 'n' else 'records'}: "
        f"{((f_ - f0) ** 2 / (f0 * (1 - f0) / q[a])).sum():.1f} / 8")

# ---------------------------------------------------------------- population and cell variables
T = X[X.point.isin(["100/1.2", "150/1.2", "200/1.2", "500/1.2", "800/1.2", "1000/1.2", "500/5", "800/5", "1000/5"])].copy()
T = T.reset_index(drop=True)
say("population: nine points,", len(T), "LJs")
t = T.m0_type + T.m1_type
T["kind"] = np.select([t == 0, t == 1, t == 2], ["PF+PF", "PF+DSA", "DSA+DSA"], "?")
T["nmu3"] = np.minimum(T.n_mu, 3).astype(int)
T["l5"] = np.floor(T.gen_a_lxy / 5).astype(int)
T["l10"] = np.floor(T.gen_a_lxy / 10).astype(int)
T["drf"] = np.floor((T.gen_dr_ref - 0.02) / 0.0025).astype(int)
T["soft_gen_pt"] = np.minimum(T.d1_pt, T.d2_pt)
T["soft"] = pd.cut(T.soft_gen_pt, [0, 10, 15, 20, 26, 35, 50, 75, 100, 150, np.inf], right=False,
                   labels=False).fillna(-1).astype(int)
aeta = ((T.d1_eta + T.d2_eta) / 2).abs()
T["reg"] = np.where(aeta < 0.9, "barrel", np.where(aeta > 1.2, "endcap", "overlap"))
# angle and crossing for DSA+DSA leading pairs (lj_distance, as p2mu2e_analysis.py)
for c in [c for c in T.columns if c.startswith(("m0_", "m1_"))]:
    T[c] = T[c].astype(float).where(T[c] != -999, np.nan)
dd = ((T.m0_type == 1) & (T.m1_type == 1)).to_numpy()
st, dist, path, legs, cross = L.emulate(T, L.bz_parabolic)
A, Bs, ok, _ = L.ordered_states(T)
idx = np.where(dd & ok & (st >= 0))[0]
ang = np.full(len(T), np.nan)
cr = np.full(len(T), np.nan)
with np.errstate(invalid="ignore", divide="ignore"):
    ang[idx] = L.angle_at(L._sub(A, idx), L._sub(Bs, idx), cross[:, idx], L.bz_parabolic)
    cc, _ = circles(L._sub(A, idx), L._sub(Bs, idx))
cr[idx] = cc
T["ang"], T["cross"], T["emu_status"], T["emu"] = ang, cr, st, dist
say(f"DSA+DSA leading pairs {int(dd.sum())}, with angle {int(np.isfinite(ang).sum())}, crossing flag {int(np.isfinite(cr).sum())}")
T["ab"] = pd.cut(T.ang, L.ANG_EDGES, right=False, labels=False).fillna(-1).astype(int)
T["xc"] = pd.Series(cr).fillna(-1).astype(int)
T["abxc"] = np.where(dd, T.ab * 2 + T.xc.clip(lower=0), -1)
if LJ_TABLE:
    T.drop(columns=[c for c in T.columns if c.startswith("m2_")]).to_parquet(LJ_TABLE)

PTS = ["100/1.2", "150/1.2", "200/1.2", "500/1.2", "800/1.2", "1000/1.2", "500/5", "800/5", "1000/5"]


def direct(df, keys, w=None, pts=None):
    """Direct standardisation of each point to the pooled mix over cells populated in all points."""
    P = pts or PTS
    wt = np.ones(len(df)) if w is None else w
    sel = df.point.isin(P).to_numpy()
    df, wt = df[sel], wt[sel]
    if keys:
        codes = df.groupby(keys, observed=True, dropna=False).ngroup().to_numpy()
    else:
        codes = np.zeros(len(df), int)
    K = codes.max() + 1
    y = df.nv.to_numpy().astype(float)
    pi = df.point.map({p: i for i, p in enumerate(P)}).to_numpy()
    n = np.zeros((len(P), K)); k = np.zeros((len(P), K))
    np.add.at(n, (pi, codes), wt)
    np.add.at(k, (pi, codes), wt * y)
    allp = (n > 0).all(axis=0)
    N = n.sum(0); Kc = k.sum(0)
    W = N[allp] / N[allp].sum()
    F = Kc[allp] / N[allp]
    f = (k[:, allp] / n[:, allp] * W).sum(1)
    var = (W ** 2 * F * (1 - F) / n[:, allp]).sum(1)
    var = np.where(var > 0, var, np.nan)
    fbar = np.nansum(f / var) / np.nansum(1 / var)
    chi2 = np.nansum((f - fbar) ** 2 / var)
    kept = N[allp].sum() / N.sum()
    kept_p = n[:, allp].sum(1) / n.sum(1)
    return dict(f=f, err=np.sqrt(var), chi2=chi2, ndf=len(P) - 1, rms=np.sqrt(np.mean((f - f.mean()) ** 2)),
                spread=f.max() - f.min(), kept=kept, kept_min=kept_p.min(), cells=int(allp.sum()))


def indirect_loo(df, keys, pts=None):
    P = pts or PTS
    df = df[df.point.isin(P)]
    """Remainder f_p - prediction from the other points' rates in the same cells (LOO)."""
    codes = df.groupby(keys, observed=True, dropna=False).ngroup().to_numpy() if keys else np.zeros(len(df), int)
    K = codes.max() + 1
    y = df.nv.to_numpy().astype(float)
    pi = df.point.map({p: i for i, p in enumerate(P)}).to_numpy()
    n = np.zeros((len(P), K)); k = np.zeros((len(P), K))
    np.add.at(n, (pi, codes), 1)
    np.add.at(k, (pi, codes), y)
    rem, err, kept = [], [], []
    for i in range(len(P)):
        no = n.sum(0) - n[i]; ko = k.sum(0) - k[i]
        okc = (no > 0) & (n[i] > 0)
        Fo = ko[okc] / no[okc]
        e = (n[i, okc] * Fo).sum()
        rem.append((k[i, okc].sum() - e) / n[i, okc].sum())
        err.append(np.sqrt((n[i, okc] * Fo * (1 - Fo)).sum()) / n[i, okc].sum())
        kept.append(n[i, okc].sum() / n[i].sum())
    rem, err = np.array(rem), np.array(err)
    return dict(rem=rem, err=err, chi2=float(((rem / err) ** 2).sum()), rms=float(np.sqrt(np.mean(rem ** 2))),
                kept_min=float(np.min(kept)))


raw = T.groupby("point").nv.agg(["size", "sum", "mean"]).reindex(PTS)
pool = raw["sum"].sum() / raw["size"].sum()
chi_raw = (((raw["mean"] - pool) ** 2) / (pool * (1 - pool) / raw["size"])).sum()
say("raw per point (records):\n" + raw.round(4).to_string() + f"\npooled {pool:.4f}, chi2 vs pooled {chi_raw:.1f} / 8")

VARS = [("fine decay length (5 cm)", ["l5"]), ("leading-pair kind", ["kind"]),
        ("fine dR (0.0025)", ["drf"]), ("soft gen muon pT", ["soft"]),
        ("DSA+DSA angle x crossing", ["abxc"]), ("barrel/overlap/endcap", ["reg"])]
rows, prow = [], []


# the m_Zd = 1.2 and 5 points share no soft-pT support at fixed dR (pT ~ 2 m_Zd / dR), so the
# standardisation is also done inside each m_Zd group, and for m_Zd = 1.2 GeV without the two
# lowest mediator masses
GROUPS = {"nine": PTS, "mZd=1.2": PTS[:6], "mZd=5": PTS[6:], "mZd=1.2 M>=200": PTS[2:6]}


def record(label, mode, keys):
    for gname, gp in GROUPS.items():
        r = direct(T, keys, pts=gp)
        ri = indirect_loo(T, keys, pts=gp)
        rows.append(dict(group=gname, step=label, mode=mode, keys="+".join(keys), chi2=r["chi2"], ndf=r["ndf"],
                         rms=r["rms"], spread=r["spread"], kept=r["kept"], kept_min_point=r["kept_min"],
                         cells=r["cells"], chi2_loo=ri["chi2"], rms_loo=ri["rms"], kept_min_loo=ri["kept_min"]))
        for i, p_ in enumerate(gp):
            prow.append(dict(group=gname, step=label, mode=mode, point=p_, f_std=r["f"][i], err=r["err"][i],
                             rem_loo=ri["rem"][i], err_loo=ri["err"][i]))
        say(f"{gname:8s} {mode:10s} {label:36s} chi2 {r['chi2']:8.1f}/{r['ndf']} rms {r['rms']:.4f} spread {r['spread']:.4f} "
            f"kept {r['kept']:.3f} (min point {r['kept_min']:.3f}) cells {r['cells']} | LOO chi2 {ri['chi2']:8.1f} rms {ri['rms']:.4f} kept min {ri['kept_min']:.3f}")


say("\n== standardisation steps ==")
record("none", "single", [])
for lab, k in VARS:
    record(lab, "single", k)
cum = []
for lab, k in VARS:
    cum = cum + k
    record("+ " + lab, "cumulative", list(cum))
record("+ muons in LJ (2, 3+)", "cumulative", list(cum) + ["nmu3"])
pd.DataFrame(rows).to_csv(f"{OUT}/steps.csv", index=False, float_format="%.6g")
PP = pd.DataFrame(prow)
PP.to_csv(f"{OUT}/points.csv", index=False, float_format="%.6g")
for gname, gp in GROUPS.items():
    q = PP[PP.group == gname]
    say(f"\n[{gname}] standardised fraction per point:\n" + q.pivot_table(index=["mode", "step"], columns="point", values="f_std", sort=False)[gp].round(4).to_string())
    say(f"\n[{gname}] LOO remainder per point (x1e3):\n" + (1e3 * q.pivot_table(index=["mode", "step"], columns="point", values="rem_loo", sort=False)[gp]).round(1).to_string())

# compositions per point
comp = []
for v in ["l10", "kind", "drf", "soft", "abxc", "reg", "nmu3"]:
    g = T.groupby(["point", v]).nv.agg(["size", "mean"]).reset_index()
    g["share"] = g["size"] / g.groupby("point")["size"].transform("sum")
    g.insert(0, "var", v)
    comp.append(g.rename(columns={v: "cell"}))
CP = pd.concat(comp)
CP.to_csv(f"{OUT}/composition.csv", index=False, float_format="%.5g")
for v in ["l10", "kind", "soft", "reg"]:
    x = CP[CP["var"] == v]
    say(f"\n== {v}: share | rate ==\n" + x.pivot_table(index="cell", columns="point", values="share")[PTS].round(3).to_string()
        + "\n" + x.pivot_table(index="cell", columns="point", values="mean")[PTS].round(3).to_string())

# ---------------------------------------------------------------- positive control
say("\n== positive controls: reweight one point in a variable, then fix that variable ==")
ctl = []
for p_, v, beta in (("200/1.2", "l5", -0.15), ("500/5", "l5", 0.15), ("200/1.2", "kind", None),
                    ("500/5", "soft", -0.4), ("800/5", "drf", 0.4)):
    sel = (T.point == p_).to_numpy()
    z = T.loc[sel, v]
    if beta is None:
        z = (z == "PF+DSA").astype(float).to_numpy()
        beta = 1.5
    else:
        z = z.to_numpy().astype(float)
    w = np.ones(len(T))
    w[sel] = np.exp(beta * (z - z.mean()))
    w[sel] *= sel.sum() / w[sel].sum()
    i = PTS.index(p_)
    for keys in ([], [v]):
        r0 = direct(T, keys)
        r1 = direct(T, keys, w=w)
        ctl.append(dict(point=p_, var=v, keys="+".join(keys) or "none", f_before=r0["f"][i], f_after=r1["f"][i],
                        shift=r1["f"][i] - r0["f"][i], err=r0["err"][i], chi2_before=r0["chi2"], chi2_after=r1["chi2"],
                        # the plant also moves the pooled standard mix; the shift of the planted point
                        # relative to the mean shift of the other eight is the part the method must remove
                        shift_rel=(r1["f"][i] - r0["f"][i]) - np.mean(np.delete(np.asarray(r1["f"]) - np.asarray(r0["f"]), i))))
C = pd.DataFrame(ctl)
C.to_csv(f"{OUT}/controls.csv", index=False, float_format="%.6g")
say(C.round(4).to_string(index=False))
open(f"{OUT}/log.txt", "w").write("\n".join(LOG) + "\n")
