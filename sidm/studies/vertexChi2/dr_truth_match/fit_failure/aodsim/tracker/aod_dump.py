"""AOD truth of the muon reconstruction around generated Zd -> mu mu decays (FWLite, CMSSW_10_6_29,
python 2.7). One JSON line per event that has a Zd daughter muon with production Lxy < 12 cm.

usage: python aod_dump.py FILELIST OUT.jsonl [first_file last_file]

Per event: lumi, event; gen = status-1 muons whose first ancestor of different |pdgId| is a Zd
(pdgId 32), with the Zd index; tracks = generalTracks within dR < 0.3 of such a muon with pt > 1
(index, kinematics, charge, hit pattern, quality, algo); muons = every reco::Muon (flags,
innerTrack index, numberOfMatches, station count, segment matches as (rawId, x, y, mask)); sa =
standAloneMuons; dsa = displacedStandAloneMuons with their valid DT/CSC hits (rawId, local x, y);
pf = PF candidates with |pdgId| 13, or charged with a track index among the dumped tracks.
"""
# pylint: disable=import-error  # CMSSW_10_6_29 (FWLite, cmsRun) modules
import json
import math
import sys

import ROOT
from DataFormats.FWLite import Events, Handle

ROOT.gROOT.SetBatch(True)

files = [l.strip() for l in open(sys.argv[1]) if l.strip()]
out = open(sys.argv[2], "w")
if len(sys.argv) > 4:
    files = files[int(sys.argv[3]):int(sys.argv[4])]

H = {"gen": (Handle("std::vector<reco::GenParticle>"), "genParticles"),
     "trk": (Handle("std::vector<reco::Track>"), "generalTracks"),
     "mu": (Handle("std::vector<reco::Muon>"), "muons"),
     "sa": (Handle("std::vector<reco::Track>"), "standAloneMuons"),
     "dsa": (Handle("std::vector<reco::Track>"), "displacedStandAloneMuons"),
     "pf": (Handle("std::vector<reco::PFCandidate>"), "particleFlow")}
HP = ROOT.reco.HitPattern
ARB = ROOT.reco.Muon.SegmentAndTrackArbitration
NOARB = ROOT.reco.Muon.NoArbitration
ROOT.gSystem.Load("libDataFormatsMuonReco")
ROOT.gInterpreter.ProcessLine('#include "DataFormats/MuonReco/interface/MuonSelectors.h"')
TMOST = ROOT.muon.TMOneStationTight
ALLARB = ROOT.muon.AllArbitrated
DT, CSC = 1, 2   # MuonSubdetId
MUON_DET = 2     # DetId::Muon


def dphi(a, b):
    d = a - b
    while d > math.pi:
        d -= 2 * math.pi
    while d < -math.pi:
        d += 2 * math.pi
    return d


def zd_daughters(gens):
    res = []
    for i in range(gens.size()):
        g = gens.at(i)
        if abs(g.pdgId()) != 13 or g.status() != 1:
            continue
        m = g
        par = None
        while m.numberOfMothers() > 0:
            m = m.mother(0)
            if abs(m.pdgId()) != 13:
                par = m
                break
        if par is None or abs(par.pdgId()) != 32:
            continue
        res.append((i, g, par))
    return res


def muon_hits(track):
    hits = []
    try:
        for k in range(track.recHitsSize()):
            h = track.recHit(k)
            if not h.isValid():
                continue
            gid = h.geographicalId()
            if gid.det() != MUON_DET or gid.subdetId() not in (DT, CSC):
                continue
            lp = h.localPosition()
            hits.append([gid.rawId(), lp.x(), lp.y(), gid.subdetId()])
    except Exception as exc:  # noqa
        hits.append(["ERR", str(exc)[:80]])
    return hits


nfile = 0
for f in files:
    nfile += 1
    ev = Events([f])
    for e in ev:
        aux = e.eventAuxiliary()
        for k, (h, lab) in H.items():
            e.getByLabel(lab, h)
        gens = H["gen"][0].product()
        dau = zd_daughters(gens)
        gl = []
        for (i, g, par) in dau:
            lxy = math.hypot(g.vx(), g.vy())
            gl.append({"i": i, "pt": g.pt(), "eta": g.eta(), "phi": g.phi(), "q": g.charge(),
                       "vx": g.vx(), "vy": g.vy(), "vz": g.vz(), "lxy": lxy,
                       "zd_pt": par.pt(), "zd_eta": par.eta(), "zd_phi": par.phi(),
                       "zd_key": "%.6g_%.6g" % (par.pt(), par.eta())})
        if not any(x["lxy"] < 12 for x in gl):
            continue
        rec = {"lumi": aux.luminosityBlock(), "event": aux.event(), "file": f.split("/")[-1],
               "gen": gl}
        trks = H["trk"][0].product()
        tl = []
        for j in range(trks.size()):
            t = trks.at(j)
            if t.pt() < 1:
                continue
            eta, phi = t.eta(), t.phi()
            if min([math.hypot(eta - x["eta"], dphi(phi, x["phi"])) for x in gl] + [9]) > 0.3:
                continue
            hp = t.hitPattern()
            first = hp.getHitPattern(HP.TRACK_HITS, 0)
            d = {"j": j, "pt": t.pt(), "eta": eta, "phi": phi, "q": t.charge(),
                 "ptErr": t.ptError(), "vx": t.vx(), "vy": t.vy(), "vz": t.vz(), "dxy": t.dxy(),
                 "npix": hp.numberOfValidPixelHits(), "pixL": hp.pixelLayersWithMeasurement(),
                 "strL": hp.stripLayersWithMeasurement(), "trkL": hp.trackerLayersWithMeasurement(),
                 "nstrip": hp.numberOfValidStripHits(),
                 "miss_in": hp.numberOfLostHits(HP.MISSING_INNER_HITS),
                 "lost": hp.numberOfLostHits(HP.TRACK_HITS),
                 "first_sub": HP.getSubStructure(first), "first_lay": HP.getLayer(first),
                 "first_valid": int(HP.validHitFilter(first)),
                 "hp": int(t.quality(ROOT.reco.TrackBase.highPurity)),
                 "algo": t.algo(), "oalgo": t.originalAlgo(), "chi2n": t.normalizedChi2()}
            try:
                ip = t.innerPosition()
                d["in_r"], d["in_z"] = math.hypot(ip.x(), ip.y()), ip.z()
            except Exception:  # noqa
                d["in_r"], d["in_z"] = -1, -999
            tl.append(d)
        rec["tracks"] = tl
        tkeys = set(x["j"] for x in tl)
        mus = H["mu"][0].product()
        ml = []
        for j in range(mus.size()):
            m = mus.at(j)
            segs = []
            for ch in m.matches():
                for s in ch.segmentMatches:
                    segs.append([ch.id.rawId(), s.x, s.y, s.mask])
            it = m.innerTrack()
            ot = m.outerTrack()
            ml.append({"j": j, "pt": m.pt(), "eta": m.eta(), "phi": m.phi(), "q": m.charge(),
                       "glb": int(m.isGlobalMuon()), "trk": int(m.isTrackerMuon()),
                       "sta": int(m.isStandAloneMuon()), "pf": int(m.isPFMuon()),
                       "type": m.type(), "itk": it.key() if it.isNonnull() else -1,
                       "itk_pt": it.pt() if it.isNonnull() else -1,
                       "otk_pt": ot.pt() if ot.isNonnull() else -1,
                       "otk_eta": ot.eta() if ot.isNonnull() else -99,
                       "otk_phi": ot.phi() if ot.isNonnull() else -99,
                       "nm_arb": m.numberOfMatches(ARB), "nm_noarb": m.numberOfMatches(NOARB),
                       "nst": m.numberOfMatchedStations(),
                       "tmost": int(ROOT.muon.isGoodMuon(m, TMOST)),
                       "allarb": int(ROOT.muon.isGoodMuon(m, ALLARB)),
                       "loose": int(ROOT.muon.isLooseMuon(m)), "segs": segs})
        rec["muons"] = ml
        sas = H["sa"][0].product()
        rec["sa"] = [{"j": j, "pt": sas.at(j).pt(), "eta": sas.at(j).eta(), "phi": sas.at(j).phi(),
                      "q": sas.at(j).charge(), "nvh": sas.at(j).numberOfValidHits()}
                     for j in range(sas.size())]
        dsas = H["dsa"][0].product()
        dl = []
        for j in range(dsas.size()):
            t = dsas.at(j)
            dl.append({"j": j, "pt": t.pt(), "eta": t.eta(), "phi": t.phi(), "q": t.charge(),
                       "nvh": t.numberOfValidHits(), "hits": muon_hits(t)})
        rec["dsa"] = dl
        pfs = H["pf"][0].product()
        pl = []
        for j in range(pfs.size()):
            p = pfs.at(j)
            if p.charge() == 0 or p.pt() < 1:
                continue
            pid = p.pdgId()
            tk = p.trackRef()
            tkey = tk.key() if tk.isNonnull() else -1
            if abs(pid) != 13 and tkey not in tkeys:
                continue
            mr = p.muonRef()
            pl.append({"j": j, "pdg": pid, "pt": p.pt(), "eta": p.eta(), "phi": p.phi(),
                       "tk": tkey, "mu": mr.key() if mr.isNonnull() else -1})
        rec["pf"] = pl
        out.write(json.dumps(rec) + "\n")
    sys.stderr.write("file %d/%d done\n" % (nfile, len(files)))
out.close()
