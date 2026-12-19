"""Track loss for all generated Zd -> mu mu decays with Lxy < 10 cm of the AODSIM sample
(4Mu, M = 500 GeV, m_Zd = 1.2 GeV, ctau = 19 mm), from aod_truth.parquet; no LJ selection.

usage: python aod_rates.py aod_truth.parquet > aod_rates.txt
"""
import sys

import numpy as np
import pandas as pd

from helix import separation

T = pd.read_parquet(sys.argv[1])
g = T.sort_values(["file", "lumi", "event", "zd", "k"])
a = g.groupby(["file", "lumi", "event", "zd"])
P = pd.DataFrame({
    "lxy": a.lxy.first(), "gdr": a.gdr.first(), "soft": a.pt.min(), "hard": a.pt.max(),
    "ntrk": a.trk_j.apply(lambda s: int((s >= 0).sum())),
    "npfmu": a.mu_pf.apply(lambda s: int((s == 1).sum())),
    "nmu": a.has_mu.sum(),
    "maxpix": a.trk_npix.max(), "minpix": a.trk_npix.min(),
    "eta": a.eta.first(), "absetamax": a.eta.apply(lambda s: s.abs().max()),
}).reset_index()
print("decays with Lxy < 10 cm:", len(P))
print("tracks found per decay:", P.ntrk.value_counts().sort_index().to_dict())
print("PF muons on the found tracks per decay:", P.npfmu.value_counts().sort_index().to_dict())
print("\ncross table ntrk x npfmu:\n", pd.crosstab(P.ntrk, P.npfmu).to_string())


def rate(df, by, bins):
    c = pd.cut(df[by], bins, right=False)
    t = df.groupby(c, observed=True).agg(n=("ntrk", "size"), one=("ntrk", lambda s: int((s == 1).sum())))
    t["f_one_track"] = (t.one / t.n).round(3)
    t["err"] = np.sqrt(t.f_one_track * (1 - t.f_one_track) / t.n).round(3)
    return t


print("\nP(exactly one track) vs soft generated pT:\n", rate(P, "soft", [0, 20, 40, 70, 100, 150, 250, 1e4]).to_string())
print("\nP(exactly one track) vs generated dR:\n", rate(P, "gdr", [0, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.03, 1]).to_string())
print("\nP(exactly one track) vs Lxy:\n", rate(P, "lxy", [0, 1, 2.9, 4.5, 6.8, 8.5, 10]).to_string())

# no-track daughters of one-track decays: other tracks near them, and the found partner track
L = T.merge(P[P.ntrk == 1][["file", "lumi", "event", "zd"]], on=["file", "lumi", "event", "zd"])
lost = L[L.trk_j < 0]
kept = L[L.trk_j >= 0]
print("\none-track decays: lost daughter tracks of any charge within dR 0.02 and pT > 0.3 pT_gen:",
      lost.n_trk_any02.value_counts().sort_index().to_dict())
print("lost daughter is the softer one:", int((lost.pt < lost.partner_pt).sum()), "of", len(lost))
print("lost daughter: standalone-only reco::Muon (same charge, dR<0.3):", lost.n_sta_only.value_counts().to_dict(),
      " DSA of the same charge within 0.3:", (lost.dsa_same_q > 0).sum(), "of", len(lost))
print("kept track: valid pixel hits", kept.trk_npix.value_counts().sort_index().to_dict(),
      " pixel layers", kept.trk_pixL.value_counts().sort_index().to_dict())
print("kept track: missing inner hits", kept.trk_miss_in.value_counts().sort_index().to_dict())
print("kept track: originalAlgo", kept.trk_oalgo.value_counts().to_dict(), " algo", kept.trk_algo.value_counts().to_dict())
print("kept track pT / its generated pT quantiles:", (kept.trk_pt / kept.pt).quantile([.1, .5, .9]).round(3).to_dict())
B2 = T.merge(P[P.ntrk == 2][["file", "lumi", "event", "zd"]], on=["file", "lumi", "event", "zd"])
print("\ntwo-track decays: valid pixel hits per track", B2.trk_npix.value_counts().sort_index().to_dict())
print("two-track decays: originalAlgo", B2.trk_oalgo.value_counts().to_dict())
print("two-track decays with both tracks <= 2 pixel hits:", int((P[P.ntrk == 2].maxpix <= 2).sum()), "of", int((P.ntrk == 2).sum()))
print("one-track decays with the kept track <= 2 pixel hits:", int((P[P.ntrk == 1].maxpix <= 2).sum()), "of", int((P.ntrk == 1).sum()))

# expected pixel layers crossed (barrel radii) vs observed for kept tracks
# separation of the two helices at the first barrel pixel layer outside the vertex and at TIB L1
G = g.copy()
G["k2"] = G.groupby(["file", "lumi", "event", "zd"]).cumcount()
A = G[G.k2 == 0].set_index(["file", "lumi", "event", "zd"])
Bm = G[G.k2 == 1].set_index(["file", "lumi", "event", "zd"]).loc[A.index]
v = (A.vx.values, A.vy.values, A.vz.values)
m1 = (A.pt.values, A.eta.values, A.phi.values, A.q.values)
m2 = (Bm.pt.values, Bm.eta.values, Bm.phi.values, Bm.q.values)
S = pd.DataFrame(index=A.index)
for r in (2.9, 6.8, 10.9, 16.0, 25.5, 34.0, 60.0):
    drp, dz = separation(v, m1, m2, r)
    S[f"rphi_{r}"] = drp * 1e4   # micrometres
    S[f"z_{r}"] = dz * 1e4
lxy = A.lxy.values
first = np.select([lxy < 2.7, lxy < 6.6, lxy < 10.7], [2.9, 6.8, 10.9], 16.0)
S["rphi_first"] = np.choose(np.searchsorted([2.9, 6.8, 10.9, 16.0], first), [S["rphi_2.9"], S["rphi_6.8"], S["rphi_10.9"], S["rphi_16.0"]])
S = S.reset_index()
P = P.merge(S, on=["file", "lumi", "event", "zd"])
P.to_parquet("aod_decays.parquet", index=False)
print("\nP(exactly one track) vs rphi separation (um) at the first barrel pixel layer outside the vertex, |eta|<1.2:")
Pb = P[P.absetamax < 1.2]
print(rate(Pb, "rphi_first", [0, 50, 100, 200, 400, 1000, 1e6]).to_string())
print("\nsame at TIB layer 1 (r = 25.5 cm), |eta|<1.2:")
print(rate(Pb, "rphi_25.5", [0, 100, 200, 400, 1000, 3000, 1e6]).to_string())
print("\nsoft pT dependence at fixed rphi separation at the first pixel layer (|eta|<1.2):")
Pb = Pb.assign(sb=pd.cut(Pb.soft, [0, 50, 100, 1e4], right=False),
               xb=pd.cut(Pb.rphi_first, [0, 100, 300, 1e6], right=False))
print(Pb.pivot_table(index="xb", columns="sb", values="ntrk",
                     aggfunc=lambda s: f"{int((s == 1).sum())}/{len(s)}", observed=True).to_string())
print("\nsoft pT dependence at fixed rphi separation at TIB L1 (|eta|<1.2):")
Pb = Pb.assign(xb=pd.cut(Pb["rphi_25.5"], [0, 200, 600, 1e6], right=False))
print(Pb.pivot_table(index="xb", columns="sb", values="ntrk",
                     aggfunc=lambda s: f"{int((s == 1).sum())}/{len(s)}", observed=True).to_string())
