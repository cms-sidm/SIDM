"""Per generated Zd-daughter muon truth from the AOD dump (aod_dump.py output, condor_aod/aod_*.jsonl).

usage: python aod_truth.py OUT.parquet JSONL [JSONL ...]

For every generated Zd -> mu mu decay with two status-1 daughters and production Lxy < 10 cm, one row
per daughter with:
- trk: the generalTracks track assigned to it (same charge, dR < 0.05, 0.5 < pT/pT_gen < 2, best
  score dR/0.005 + |pT/pT_gen - 1|/0.1, the two daughters assigned jointly so no track is used
  twice); its hit pattern (valid pixel hits, pixel/strip/tracker layers with measurement, missing
  inner hits, first-hit substructure and layer), highPurity, algo, originalAlgo;
- n_trk_any02: tracks of any charge within dR < 0.02 with pT > 0.3 pT_gen;
- mu: the reco::Muon whose innerTrack is that track (flags, numberOfMatches with
  SegmentAndTrackArbitration and NoArbitration, matched stations, TMOneStationTight, AllArbitrated,
  isLooseMuon), and the nearest standalone-only reco::Muon (no inner track) within dR < 0.3 of the
  same charge;
- pf: pdgId of the PF candidate built on that track (0 = none);
- dsa: displacedStandAloneMuons within dR < 0.3 (count, nearest of the same charge: pT, hits) and,
  for that nearest DSA, the number of its DT/CSC hits found among the segment matches of each
  reco::Muon (LLPNanoAOD's getMatches rule: same rawId, |dx|, |dy| < 1e-6), recorded for the
  muon on the partner daughter's track;
- sa: standAloneMuons within dR < 0.3.
Event keys: lumi, event, the sorted float32 pT values of all DSA tracks (for the NanoAOD match).
"""
import json
import math
import sys

import numpy as np
import pandas as pd


def dphi(a, b):
    return (a - b + math.pi) % (2 * math.pi) - math.pi


def dr(e1, p1, e2, p2):
    return math.hypot(e1 - e2, dphi(p1, p2))


def seg_hits_in(dsa_hits, segs):
    n = 0
    for h in dsa_hits:
        if h[0] == "ERR":
            continue
        for s in segs:
            if s[0] == h[0] and abs(s[1] - h[1]) < 1e-6 and abs(s[2] - h[2]) < 1e-6:
                n += 1
                break
    return n


rows = []
for path in sys.argv[2:]:
    for line in open(path):
        e = json.loads(line)
        dsa_key = ",".join("%.9g" % x for x in sorted(np.float32([d["pt"] for d in e["dsa"]]).tolist()))
        zd = {}
        for g in e["gen"]:
            zd.setdefault(g["zd_key"], []).append(g)
        for key, gs in zd.items():
            if len(gs) != 2 or gs[0]["lxy"] >= 10:
                continue
            # joint track assignment
            cand = []
            for k, g in enumerate(gs):
                for t in e["tracks"]:
                    if t["q"] != g["q"]:
                        continue
                    d = dr(t["eta"], t["phi"], g["eta"], g["phi"])
                    r = t["pt"] / g["pt"]
                    if d < 0.05 and 0.5 < r < 2:
                        cand.append((d / 0.005 + abs(r - 1) / 0.1, k, t["j"]))
            cand.sort()
            tk, used = {}, set()
            for sc, k, j in cand:
                if k in tk or j in used:
                    continue
                tk[k] = j
                used.add(j)
            tracks = {t["j"]: t for t in e["tracks"]}
            mu_on = {m["itk"]: m for m in e["muons"] if m["itk"] >= 0}
            pf_on = {p["tk"]: p for p in e["pf"] if p["tk"] >= 0}
            gdr = dr(gs[0]["eta"], gs[0]["phi"], gs[1]["eta"], gs[1]["phi"])
            per = []
            for k, g in enumerate(gs):
                r = {"lumi": e["lumi"], "event": e["event"], "file": e["file"], "dsa_key": dsa_key,
                     "zd": key, "k": k, "pt": g["pt"], "eta": g["eta"], "phi": g["phi"], "q": g["q"],
                     "lxy": g["lxy"], "vx": g["vx"], "vy": g["vy"], "vz": g["vz"], "gdr": gdr,
                     "partner_pt": gs[1 - k]["pt"]}
                r["n_trk_any02"] = sum(1 for t in e["tracks"] if dr(t["eta"], t["phi"], g["eta"], g["phi"]) < 0.02
                                       and t["pt"] > 0.3 * g["pt"])
                j = tk.get(k, -1)
                r["trk_j"] = j
                if j >= 0:
                    t = tracks[j]
                    for f in ("pt", "eta", "phi", "npix", "pixL", "strL", "trkL", "nstrip", "miss_in", "lost",
                              "first_sub", "first_lay", "hp", "algo", "oalgo", "chi2n", "dxy"):
                        r["trk_" + f] = t[f]
                    r["trk_dr"] = dr(t["eta"], t["phi"], g["eta"], g["phi"])
                m = mu_on.get(j) if j >= 0 else None
                r["has_mu"] = int(m is not None)
                if m is not None:
                    for f in ("j", "pt", "glb", "trk", "sta", "pf", "nm_arb", "nm_noarb", "nst", "tmost", "allarb",
                              "loose"):
                        r["mu_" + f] = m[f]
                    r["mu_nseg"] = len(m["segs"])
                p = pf_on.get(j) if j >= 0 else None
                r["pf_pdg"] = p["pdg"] if p is not None else 0
                r["pf_mu"] = p["mu"] if p is not None else -1
                # standalone-only reco::Muon near the daughter, same charge
                so = [(dr(m2["eta"], m2["phi"], g["eta"], g["phi"]), m2) for m2 in e["muons"]
                      if m2["itk"] < 0 and m2["q"] == g["q"]]
                so = [x for x in so if x[0] < 0.3]
                r["n_sta_only"] = len(so)
                # all reco::Muons near the daughter (any type) within 0.05
                r["n_mu_near005"] = sum(1 for m2 in e["muons"] if dr(m2["eta"], m2["phi"], g["eta"], g["phi"]) < 0.05)
                ds = [(dr(d["eta"], d["phi"], g["eta"], g["phi"]), d) for d in e["dsa"]]
                ds = [x for x in ds if x[0] < 0.3]
                r["n_dsa03"] = len(ds)
                dq = sorted([x for x in ds if x[1]["q"] == g["q"]], key=lambda x: x[0])
                r["dsa_same_q"] = len(dq)
                if dq:
                    d = dq[0][1]
                    r["dsa_j"], r["dsa_pt"], r["dsa_dr"] = d["j"], d["pt"], dq[0][0]
                    r["dsa_nhits"] = len([h for h in d["hits"] if h[0] != "ERR"])
                    r["_dsa_hits"] = d["hits"]
                r["n_sa03"] = sum(1 for s in e["sa"] if dr(s["eta"], s["phi"], g["eta"], g["phi"]) < 0.3)
                r["_muons"] = e["muons"]
                per.append(r)
            # cross information: the DSA of this daughter vs the muon on the partner's track, and
            # the partner's arbitrated-segment overlap
            for k in (0, 1):
                r, o = per[k], per[1 - k]
                r["partner_has_trk"] = int(o["trk_j"] >= 0)
                r["partner_has_mu"] = o["has_mu"]
                r["partner_mu_pf"] = o.get("mu_pf", -1)
                hits = r.get("_dsa_hits")
                if hits is not None:
                    r["dsa_hits_in_partner_mu"] = (seg_hits_in(hits, [m for m in r["_muons"]
                                                                      if m["j"] == o.get("mu_j")][0]["segs"])
                                                   if o["has_mu"] else -1)
                    r["dsa_hits_in_own_mu"] = (seg_hits_in(hits, [m for m in r["_muons"]
                                                                  if m["j"] == r.get("mu_j")][0]["segs"])
                                               if r["has_mu"] else -1)
                    # hits of this daughter's DSA among any muon's segments
                    r["dsa_hits_in_any_mu"] = max([seg_hits_in(hits, m["segs"]) for m in r["_muons"]] + [0])
            for r in per:
                r.pop("_dsa_hits", None)
                r.pop("_muons", None)
                rows.append(r)

T = pd.DataFrame(rows)
T.to_parquet(sys.argv[1], index=False)
print("daughter rows", len(T), "decays", len(T) // 2, "events", T[["file", "lumi", "event"]].drop_duplicates().shape[0])
