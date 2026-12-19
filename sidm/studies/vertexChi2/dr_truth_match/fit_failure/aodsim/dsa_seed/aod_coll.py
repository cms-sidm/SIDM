"""FWLite (python 2, CMSSW_10_6_29): for every generated signal muon (status 1, ancestor |pdgId| 32)
of the AODSIM files, the best-matching track of each muon track collection.

usage: python aod_coll.py OUT.tsv FILE [FILE ...]

Matching per collection: greedy unique assignment by dR(track eta/phi at its reference point,
gen eta and gen phi rotated back to the beam line through the 3.8 T solenoid), cut 0.3 (same as
extract_mu.py); 0.02 for the tracker-track collections (generalTracks, displacedTracks). Per match: pt, ptError, charge, eta, phi, dR, valid muon stations, valid hits,
chi2/ndof, and for track collections with a TrackExtra in AOD the momentum and position at the
innermost and outermost hit. Plus the reco::Muon whose outer track is the matched standAloneMuons
or whose inner track is the matched generalTrack (types and track pts).
"""
# pylint: disable=import-error  # CMSSW_10_6_29 (FWLite, cmsRun) modules
import sys, math
import ROOT
ROOT.gROOT.SetBatch(True)
from DataFormats.FWLite import Events, Handle

out = sys.argv[1]
files = sys.argv[2:]
KAPPA = 0.3 * 3.8

COLLS = [
    ("dsa", "displacedStandAloneMuons", ""),
    ("sa", "standAloneMuons", ""),
    ("sav", "standAloneMuons", "UpdatedAtVtx"),
    ("rsa", "refittedStandAloneMuons", ""),
    ("rsav", "refittedStandAloneMuons", "UpdatedAtVtx"),
    ("dgl", "displacedGlobalMuons", ""),
    ("glb", "globalMuons", ""),
    ("trk", "generalTracks", ""),
    ("dtk", "displacedTracks", ""),
]
EXTRA = set(["dsa", "sa", "rsa", "dgl", "glb"])  # TrackExtra stored in AOD for these
handles = dict((k, Handle("std::vector<reco::Track>")) for k, _, _ in COLLS)
hgen = Handle("std::vector<reco::GenParticle>")
hmu = Handle("std::vector<reco::Muon>")


def dphi(a, b):
    d = a - b
    while d > math.pi:
        d -= 2 * math.pi
    while d < -math.pi:
        d += 2 * math.pi
    return d


def gen_muons(gens):
    res = []
    for i in range(gens.size()):
        g = gens.at(i)
        if abs(g.pdgId()) != 13 or g.status() != 1:
            continue
        m = g.mother(0) if g.numberOfMothers() > 0 else None
        n = 0
        while m is not None and abs(m.pdgId()) == 13 and n < 30:
            m = m.mother(0) if m.numberOfMothers() > 0 else None
            n += 1
        if m is None or abs(m.pdgId()) != 32:
            continue
        rho = math.hypot(g.vx(), g.vy()) / 100.0
        z = abs(g.vz()) / 100.0
        leff = min(rho, 2.95)
        if z > 3.0:
            leff = min(leff, 3.0 * rho / max(z, 1e-6))
        q = g.charge()
        phipca = g.phi() + q * KAPPA * leff / g.pt()
        phipca = math.atan2(math.sin(phipca), math.cos(phipca))
        res.append(dict(g=g, pt=g.pt(), p=g.p(), eta=g.eta(), phi=g.phi(), q=q, vx=g.vx(), vy=g.vy(),
                        vz=g.vz(), lxy=math.hypot(g.vx(), g.vy()), phipca=phipca, zd=id(m),
                        zd_pt=m.pt(), zd_key=(round(m.pt(), 4), round(m.eta(), 4))))
    return res


def match(gl, trks, cut=0.3):
    cand = []
    for i, gm in enumerate(gl):
        for j in range(trks.size()):
            t = trks.at(j)
            dr = math.hypot(t.eta() - gm["eta"], dphi(t.phi(), gm["phipca"]))
            if dr < cut:
                cand.append((dr, i, j))
    cand.sort()
    ug, ut, res = set(), set(), {}
    for dr, i, j in cand:
        if i in ug or j in ut:
            continue
        ug.add(i); ut.add(j)
        res[i] = (j, dr)
    return res


cols = ["file", "run", "lumi", "event", "gi", "g_pt", "g_p", "g_eta", "g_phi", "g_q", "g_vx", "g_vy",
        "g_vz", "g_lxy", "zd_pt", "sib_dr"]
for k, _, _ in COLLS:
    cols += [k + "_" + c for c in ("idx", "dr", "pt", "p", "ptErr", "qoverpErr", "q", "eta", "phi", "nst",
                                    "nhit", "nchi2", "ndof")]
    if k in EXTRA:
        cols += [k + "_" + c for c in ("inP", "inPt", "inR", "inZ", "outP", "outPt", "outR", "outZ")]
cols += ["mu_type", "mu_isGlb", "mu_isTrk", "mu_isSA", "mu_pt", "mu_innerPt", "mu_outerPt", "mu_globalPt",
         "mu_tunePPt"]

fo = open(out, "w")
fo.write("\t".join(cols) + "\n")
for fi, fn in enumerate(files):
    events = Events([fn])
    for ev in events:
        aux = ev.eventAuxiliary()
        ev.getByLabel("genParticles", hgen)
        gl = gen_muons(hgen.product())
        if not gl:
            continue
        # sibling dR
        for a in gl:
            sib = [b for b in gl if b is not a and b["zd"] == a["zd"]]
            a["sib_dr"] = math.hypot(a["eta"] - sib[0]["eta"], dphi(a["phi"], sib[0]["phi"])) if sib else -1
        rows = [dict(file=fi, run=aux.run(), lumi=aux.luminosityBlock(), event=aux.event(), gi=i,
                     g_pt=g["pt"], g_p=g["p"], g_eta=g["eta"], g_phi=g["phi"], g_q=g["q"], g_vx=g["vx"],
                     g_vy=g["vy"], g_vz=g["vz"], g_lxy=g["lxy"], zd_pt=g["zd_pt"], sib_dr=g["sib_dr"])
                for i, g in enumerate(gl)]
        trk_by = {}
        for k, lab, inst in COLLS:
            ok = ev.getByLabel(lab, inst, handles[k]) if inst else ev.getByLabel(lab, handles[k])
            if not ok or not handles[k].isValid():
                continue
            trks = handles[k].product()
            trk_by[k] = trks
            mm = match(gl, trks, 0.02 if k in ("trk", "dtk") else 0.3)
            for i, (j, dr) in mm.items():
                t = trks.at(j)
                r = rows[i]
                r[k + "_idx"] = j; r[k + "_dr"] = dr; r[k + "_pt"] = t.pt(); r[k + "_p"] = t.p()
                r[k + "_ptErr"] = t.ptError(); r[k + "_qoverpErr"] = t.qoverpError(); r[k + "_q"] = t.charge()
                r[k + "_eta"] = t.eta(); r[k + "_phi"] = t.phi()
                hp = t.hitPattern()
                r[k + "_nst"] = hp.muonStationsWithValidHits(); r[k + "_nhit"] = hp.numberOfValidHits()
                r[k + "_nchi2"] = t.normalizedChi2(); r[k + "_ndof"] = t.ndof()
                if k in EXTRA:
                    try:
                        im, ip = t.innerMomentum(), t.innerPosition()
                        om, op = t.outerMomentum(), t.outerPosition()
                        r[k + "_inP"] = im.R(); r[k + "_inPt"] = im.Rho(); r[k + "_inR"] = ip.Rho(); r[k + "_inZ"] = ip.Z()
                        r[k + "_outP"] = om.R(); r[k + "_outPt"] = om.Rho(); r[k + "_outR"] = op.Rho(); r[k + "_outZ"] = op.Z()
                    except Exception:
                        pass
        ev.getByLabel("muons", hmu)
        mus = hmu.product()
        # reco::Muon matched to gen by its own momentum direction, greedy, dR at PCA < 0.3
        mlist = []
        for i, gm in enumerate(gl):
            for j in range(mus.size()):
                m = mus.at(j)
                dr = math.hypot(m.eta() - gm["eta"], dphi(m.phi(), gm["phipca"]))
                if dr < 0.3:
                    mlist.append((dr, i, j))
        mlist.sort(); ug, um = set(), set()
        for dr, i, j in mlist:
            if i in ug or j in um:
                continue
            ug.add(i); um.add(j)
            m = mus.at(j); r = rows[i]
            r["mu_type"] = m.type(); r["mu_isGlb"] = int(m.isGlobalMuon()); r["mu_isTrk"] = int(m.isTrackerMuon())
            r["mu_isSA"] = int(m.isStandAloneMuon()); r["mu_pt"] = m.pt()
            r["mu_innerPt"] = m.innerTrack().pt() if m.innerTrack().isNonnull() else ""
            r["mu_outerPt"] = m.outerTrack().pt() if m.outerTrack().isNonnull() else ""
            r["mu_globalPt"] = m.globalTrack().pt() if m.globalTrack().isNonnull() else ""
            try:
                r["mu_tunePPt"] = m.tunePMuonBestTrack().pt()
            except Exception:
                pass
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    sys.stdout.write("done %s\n" % fn)
    sys.stdout.flush()
fo.close()
