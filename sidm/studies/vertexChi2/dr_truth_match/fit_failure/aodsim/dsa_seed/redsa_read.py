"""FWLite (python 2): read the output of redsa_cfg.py. Per generated signal muon, the matched track of
the stored DSA collection and of each re-run collection (reDsa, reDsaStdSeed, reDsaSeedRefit) and of the
stored standAloneMuons (""), matching as in aod_coll.py (greedy unique, dR at the beam-line point < 0.3),
plus the seed of the matched track (TrackExtra::seedRef): |p| = 1/|signedInverseMomentum|, its charge
sign, and number of hits; the momentum at the innermost hit (TrackExtra).

usage: python redsa_read.py OUT.tsv FILE [FILE ...]
"""
# pylint: disable=import-error  # CMSSW_10_6_29 (FWLite, cmsRun) modules
import sys, math
import ROOT
ROOT.gROOT.SetBatch(True)
from DataFormats.FWLite import Events, Handle

KAPPA = 0.3 * 3.8
out, files = sys.argv[1], sys.argv[2:]
COLLS = [("dsa", "displacedStandAloneMuons", "", "RECO"), ("re", "reDsa", "", "REDSA"),
         ("std", "reDsaStdSeed", "", "REDSA"), ("srf", "reDsaSeedRefit", "", "REDSA"),
         ("sa", "standAloneMuons", "", "RECO")]
H = dict((k, Handle("std::vector<reco::Track>")) for k, _, _, _ in COLLS)
hgen = Handle("std::vector<reco::GenParticle>")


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
        ph = g.phi() + g.charge() * KAPPA * leff / g.pt()
        res.append(dict(pt=g.pt(), p=g.p(), eta=g.eta(), phi=g.phi(), q=g.charge(), lxy=math.hypot(g.vx(), g.vy()),
                        phipca=math.atan2(math.sin(ph), math.cos(ph)), zd=(round(m.pt(), 3), round(m.eta(), 4))))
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
        ug.add(i); ut.add(j); res[i] = (j, dr)
    return res


cols = ["file", "event", "gi", "g_pt", "g_p", "g_eta", "g_q", "g_lxy", "sib_dr"]
for k, _, _, _ in COLLS:
    cols += [k + "_" + c for c in ("dr", "pt", "p", "ptErr", "q", "nst", "nhit", "inP", "inR", "seedP", "seedQ",
                                   "seedNhits", "seedOk")]
fo = open(out, "w")
fo.write("\t".join(cols) + "\n")
for fi, fn in enumerate(files):
    for ev in Events([fn]):
        ev.getByLabel("genParticles", hgen)
        gl = gen_muons(hgen.product())
        if not gl:
            continue
        rows = []
        for i, g in enumerate(gl):
            sib = [b for b in gl if b is not g and b["zd"] == g["zd"]]
            sdr = math.hypot(g["eta"] - sib[0]["eta"], dphi(g["phi"], sib[0]["phi"])) if sib else -1
            rows.append(dict(file=fi, event=ev.eventAuxiliary().event(), gi=i, g_pt=g["pt"], g_p=g["p"],
                             g_eta=g["eta"], g_q=g["q"], g_lxy=g["lxy"], sib_dr=sdr))
        for k, lab, inst, proc in COLLS:
            if not ev.getByLabel(lab, inst, proc, H[k]) or not H[k].isValid():
                continue
            trks = H[k].product()
            for i, (j, dr) in match(gl, trks).items():
                t = trks.at(j); r = rows[i]
                r[k + "_dr"] = dr; r[k + "_pt"] = t.pt(); r[k + "_p"] = t.p(); r[k + "_ptErr"] = t.ptError()
                r[k + "_q"] = t.charge(); r[k + "_nst"] = t.hitPattern().muonStationsWithValidHits()
                r[k + "_nhit"] = t.hitPattern().numberOfValidHits()
                try:
                    r[k + "_inP"] = t.innerMomentum().R(); r[k + "_inR"] = t.innerPosition().Rho()
                except Exception:
                    pass
                try:
                    sr = t.seedRef()
                    if sr.isAvailable():
                        s = sr.get()
                        im = s.startingState().parameters().signedInverseMomentum()
                        r[k + "_seedP"] = 1.0 / abs(im) if im != 0 else ""
                        r[k + "_seedQ"] = 1 if im > 0 else -1
                        r[k + "_seedNhits"] = s.nHits()
                        r[k + "_seedOk"] = 1
                except Exception:
                    r[k + "_seedOk"] = 0
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    sys.stdout.write("done %s\n" % fn); sys.stdout.flush()
fo.close()
