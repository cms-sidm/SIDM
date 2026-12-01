"""DSA muon pT response against the generated pT: size, dependences, and which estimate moves it.

usage: python dsa_pt_response.py IN_DIR > OUT_DIR/summary.txt

IN_DIR is the group-area directory vertexChi2_fit_failure_inputs/dsa_pt_response/, holding
- muons_2018.parquet: one row per generated muon from a dark photon, all 180 2018 samples of the
  v10 grid, with the DSA muon matched to it (matched: dR < 0.1 to the generated direction rotated
  to the beam line, greedy unique per event); g_* generated, d_* the DSA track (pT, its error,
  charge, d_trkNumPlanes = stations), gen_dr the generated dR of the two daughters, M, mzd, ctau,
  ch4 (4Mu). Selections: S0 = matched; S1 = S0 and pT > 10 GeV, |eta| < 2.4, displaced ID,
  eta-phi veto; S2 = S1 and the cross-cleaning "all" (sidm/definitions/cuts.py);
- zd/*.parquet: per dark photon decaying to muons, the generated and reconstructed (both-muon S2)
  LJ pT and, in 4Mu, the four-muon mass;
- run3_2022/*.parquet, run3_2024/*.parquet: the same per-muon rows for the Run 3 samples (d_sel =
  S1);
- redsa_a.tsv: the DSA muons of the one AODSIM sample (4Mu_500GeV_1p2GeV_19p0mm), generated pT
  100 to 500 GeV, reconstructed again: dsa_* stored, re_* re-run with the DSA configuration,
  std_* with the standard standalone seeds, srf_* with seed refit; *_seed* the seed's momentum,
  charge and hit count;
- aod_0.tsv to aod_2.tsv: per generated muon of that sample, the matched track of each AOD
  collection: dsa (displacedStandAloneMuons), sa (standAloneMuons), sav (updated at vertex), rsa /
  rsav (refitted standalone), glb (global), trk (tracker).
r = reconstructed pT / generated pT; "below" = share with r < 1; flip = charge differs; pull =
q_gen (q/pT reco - q/pT gen) / sigma(q/pT); "isolated" = generated dR >= 0.05.
"""
import sys
import glob, numpy as np, pandas as pd, pyarrow.parquet as pq
D = sys.argv[1].rstrip("/") + "/"
pd.set_option("display.width", 250)
cols = ["g_pt", "aeta", "g_lxy", "gen_dr", "g_q", "d_pt", "d_ptErr", "d_charge", "d_trkNumPlanes", "S1", "S2", "M", "mzd", "ch4", "ctau"]
d = pq.read_table(D + "muons_2018.parquet", columns=cols, filters=[("matched", "==", True)]).to_pandas()
for c in ("g_pt", "aeta", "g_lxy", "gen_dr", "d_pt", "d_ptErr"):
    d[c] = d[c].astype("float32")
print("matched", len(d), "S1", int(d.S1.sum()), "S2", int(d.S2.sum()))
d["r"] = d.d_pt / d.g_pt
d["flip"] = d.d_charge != d.g_q
d["krel"] = d.g_q * d.d_charge * d.g_pt / d.d_pt - 1
d["pull"] = d.g_q * (d.d_charge / d.d_pt - d.g_q / d.g_pt) / (d.d_ptErr / d.d_pt ** 2)
d["reg"] = np.where(d.aeta < 0.9, "barrel", np.where(d.aeta < 1.2, "overlap", "endcap"))
PB = [(30, 50), (100, 200), (200, 500)]


def line(tag, g):
    if len(g) == 0:
        print(f"{tag:60s} n 0"); return
    b = (g.r < 1).mean()
    print(f"{tag:60s} n {len(g):8d} below {b:.3f} +- {np.sqrt(b*(1-b)/len(g)):.3f} med {g.r.median():.3f} flip {g.flip.mean():.3f}")


print("== A: selection x region x gen pT")
for sel in ("S0", "S1", "S2"):
    x = d if sel == "S0" else d[d[sel]]
    for reg in ("barrel", "endcap"):
        for lo, hi in PB:
            line(f"{sel} {reg} [{lo},{hi})", x[(x.reg == reg) & (x.g_pt >= lo) & (x.g_pt < hi)])
print("== B: flip rates. all matched", round(d.flip.mean(), 4), " gen dR>=0.05", round(d[d.gen_dr >= 0.05].flip.mean(), 4), "n", int((d.gen_dr >= 0.05).sum()))
b = d[d.S1 & (d.reg == "barrel") & (d.g_pt >= 100) & (d.g_pt < 200)]
iso = b[b.gen_dr >= 0.05]
print("S1 barrel 100-200, gen dR>=0.05: n", len(iso), "P(krel>0)", round((iso.krel > 0).mean(), 4), "P(krel<-2)", round((iso.krel < -2).mean(), 4),
      "P(-2<=krel<=-1)", round(((iso.krel >= -2) & (iso.krel <= -1)).mean(), 4), "median krel", round(iso.krel.median(), 4), "below", round((iso.r < 1).mean(), 4))
ns = iso[~iso.flip]
print("   same charge only: n", len(ns), "below", round((ns.r < 1).mean(), 4), "median r", round(ns.r.median(), 4))
pl = iso.pull[np.isfinite(iso.pull)]
q = np.percentile(pl, [16, 25, 50, 75, 84])
print("   pull: median", round(q[2], 3), "IQR width", round((q[3] - q[1]) / 1.349, 3), "half 68", round((q[4] - q[0]) / 2, 3), "frac |pull|>3", round((pl.abs() > 3).mean(), 4))
print("== D: stations (S1, gen pT 100-500)")
x = d[d.S1 & (d.g_pt >= 100) & (d.g_pt < 500)]
print("   n all regions", len(x))
for reg in ("all", "barrel", "endcap"):
    y = x if reg == "all" else x[x.reg == reg]
    for ns_, g in y.groupby("d_trkNumPlanes"):
        if len(g) > 500:
            line(f"   {reg} stations {ns_:g}", g)
print("== E: m_Zd alone (S1 barrel 100-200)")
for mz, g in b.groupby("mzd"):
    line(f"   mzd {mz:g}", g)
    line(f"   mzd {mz:g} gen dR>=0.05", g[g.gen_dr >= 0.05])
print("== F: decay radius (S1 barrel 100-200, gen dR>=0.05)")
LB = [0, 1, 30, 110, 180, 300, 400, 1e5]
for i in range(len(LB) - 1):
    line(f"   Lxy [{LB[i]:g},{LB[i+1]:g})", iso[(iso.g_lxy >= LB[i]) & (iso.g_lxy < LB[i + 1])])
print("== G: bound-state mass and channel (S1 barrel 100-200, gen dR>=0.05)")
for M, g in iso.groupby("M"):
    line(f"   M {M}", g)
for c, g in iso.groupby("ch4"):
    line(f"   ch4 {c}", g)
print("== G2: fine gen pT, S1 barrel, gen dR>=0.05, same charge and all")
x = d[d.S1 & (d.reg == "barrel") & (d.gen_dr >= 0.05)]
for lo, hi in [(10, 20), (20, 30), (30, 50), (50, 100), (100, 200), (200, 500)]:
    g = x[(x.g_pt >= lo) & (x.g_pt < hi)]
    line(f"   pT [{lo},{hi})", g)
del d
print("== H: Z_d level")
zz = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "zd/*.parquet"))], ignore_index=True)
zz["lj"] = (zz.n == 2) & (zz.nS2 == 2)
zz["ratio"] = np.hypot(zz._r1, zz._r2) / np.hypot(zz._g1, zz._g2)
L = zz[zz.lj]
print("Z_d", len(zz), "both muons S2", len(L))
for M, g in L.groupby("M"):
    q = g.ratio.quantile([0.16, 0.5, 0.84])
    print(f"   LJ pT reco/gen M {M}: n {len(g)} median {q[0.5]:.3f} half68 {(q[0.84]-q[0.16])/2:.3f} below {(g.ratio<1).mean():.3f}")
ev = ["sid", "file", "ev"]
z4 = zz[zz.ch4 == 1]
k = z4.groupby(ev).agg(nl=("lj", "sum"), nz=("lj", "size"), M=("M", "first"), **{c: (c, "sum") for c in ["_r0", "_r1", "_r2", "_r3", "_g0", "_g1", "_g2", "_g3"]})
k = k[(k.nl == 2) & (k.nz == 2)]
mr = np.sqrt(np.maximum(k._r0**2 - k._r1**2 - k._r2**2 - k._r3**2, 0)); mg = np.sqrt(np.maximum(k._g0**2 - k._g1**2 - k._g2**2 - k._g3**2, 0))
k["mr"] = mr / mg
for M, g in k.groupby("M"):
    q = g.mr.quantile([0.16, 0.5, 0.84])
    print(f"   4Mu m(4 DSA)/m(gen) M {M}: n {len(g)} median {q[0.5]:.3f} half68 {(q[0.84]-q[0.16])/2:.3f}")
print("== I: Run 3")
for era in ("2022", "2024"):
    fs = sorted(glob.glob(D + f"run3_{era}/*.parquet"))
    x = pd.concat([pd.read_parquet(f, columns=["g_pt", "g_eta", "g_q", "gen_dr", "d_i", "d_dr", "d_pt", "d_charge", "d_sel"]) for f in fs], ignore_index=True)
    x = x[(x.d_i >= 0) & (x.d_dr < 0.1)]
    x["r"] = x.d_pt / x.g_pt; x["flip"] = x.d_charge != x.g_q
    for reg, m in (("barrel", x.g_eta.abs() < 0.9), ("endcap", x.g_eta.abs() >= 1.2)):
        for lo, hi in PB:
            line(f"   {era} S1 {reg} [{lo},{hi})", x[m & x.d_sel.astype(bool) & (x.g_pt >= lo) & (x.g_pt < hi)])
print("== J: re-reconstruction with other seeds")
t = pd.read_csv(D + "redsa_a.tsv", sep="\t")
t = t[pd.to_numeric(t.g_pt, errors="coerce").notna()]
for c in t.columns:
    t[c] = pd.to_numeric(t[c], errors="coerce")
c = t[(t.g_pt >= 100) & (t.g_pt < 500)]
for kk in ("dsa", "re", "std", "srf"):
    c = c[c[kk + "_pt"].notna() & (c[kk + "_dr"] < 0.1)]
print("   common n", len(c), {kk: round((c[kk + "_pt"] / c.g_pt).median(), 3) for kk in ("dsa", "re", "std", "srf")},
      "below", {kk: round(((c[kk + "_pt"] / c.g_pt) < 1).mean(), 3) for kk in ("dsa", "re", "std")})
print("   identical re vs stored dsa pt (|diff|<1e-6 rel):", round((np.abs(c.re_pt / c.dsa_pt - 1) < 1e-6).mean(), 4))
for reg, m in (("barrel", c.g_eta.abs() < 0.9), ("endcap", c.g_eta.abs() >= 1.2)):
    g = c[m]
    print(f"   {reg} n {len(g)} DSA-seed one hit {(g.re_seedNhits == 1).mean():.3f} median seed p/gen p {(g.re_seedP / g.g_p).median():.3f} seed charge wrong {(g.re_seedQ != g.g_q).mean():.3f}"
          f" | std seed one hit {(g.std_seedNhits == 1).mean():.3f} median p/gen {(g.std_seedP / g.g_p).median():.3f} charge wrong {(g.std_seedQ != g.g_q).mean():.3f}")
    print(f"      medians r: dsa {(g.dsa_pt/g.g_pt).median():.3f} std {(g.std_pt/g.g_pt).median():.3f}")
print("== K: AOD collections")
a = pd.concat([pd.read_csv(f, sep="\t", low_memory=False) for f in sorted(glob.glob(D + "aod_[0-9].tsv"))], ignore_index=True)
for c_ in a.columns:
    a[c_] = pd.to_numeric(a[c_], errors="coerce")
a = a[a.g_pt.notna()]
ok = {kk: a[kk + "_pt"].notna() & (a[kk + "_dr"] < 0.1) for kk in ("dsa", "sa", "sav", "rsa", "rsav", "glb", "trk")}
bar = (a.g_eta.abs() < 0.9) & (a.g_pt >= 100) & (a.g_pt < 200)
cm = a[bar & ok["dsa"] & ok["sa"] & ok["sav"] & ok["rsa"] & ok["rsav"]]
print("   barrel 100-200 common5 n", len(cm), {kk: round((cm[kk + "_pt"] / cm.g_pt).median(), 3) for kk in ("dsa", "sa", "sav", "rsa", "rsav")})
inn = a[(a.g_lxy < 30) & ok["dsa"] & ok["glb"] & ok["trk"] & (a.g_pt >= 100) & (a.g_pt < 500)]
print("   Lxy<30, 100-500, dsa&glb&trk n", len(inn), {kk: round((inn[kk + "_pt"] / inn.g_pt).median(), 3) for kk in ("dsa", "glb", "trk")})
m = a[bar & ok["dsa"] & a.dsa_inPt.notna()]
print("   barrel 100-200 dsa innermost-hit pT / gen pT median", round((m.dsa_inPt / m.g_pt).median(), 3), "n", len(m))
