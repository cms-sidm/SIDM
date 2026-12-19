"""Define all commonly used objects"""

import awkward as ak
import numpy as np
from sidm.tools.utilities import matched, get_pairs, dR

# define helper functions
def pid(part, val):
    return part[abs(part.pdgId) == val]

def toPid(part, val):
    return part[ak.all(abs(part.children.pdgId) == val, axis=-1)]

def fromPid(part, val):
    return part[abs(part.parent.pdgId) == val]

def yesMu(lj):
    return lj[lj.muon_n > 0]

def noMu(lj):
    return lj[lj.muon_n == 0]

def noDsa(lj):
    return lj[lj.dsaMu_n == 0]

def noPf(lj):
    return lj[lj.pfMu_n == 0]

def noE(lj):
    return lj[lj.electron_n == 0]

def noPhoton(lj):
    return lj[lj.photon_n == 0]

def nE(lj, n):
    return lj[lj.electron_n == n]

def nPhoton(lj, n):
    return lj[lj.photon_n == n]

# These are diagnostic views, not an exhaustive partition: mixed PF/DSA and
# mixed electron/photon jets belong to their parent but neither pure child.
lj_parents = {
    "mu_ljs": "ljs",
    "egm_ljs": "ljs",
    "pfmu_ljs": "mu_ljs",
    "dsamu_ljs": "mu_ljs",
    "electron_ljs": "egm_ljs",
    "photon_ljs": "egm_ljs",
}
lj_candidate_names = ("candidate_ljs", "candidate_mu_ljs", "candidate_egm_ljs")

def lj_membership(ljs, selected):
    """Per-event membership by the stable reconstruction index, never rank/pT."""
    return ak.fill_none(ak.any(
        ljs.idx[:, :, None] == selected.idx[:, None, :], axis=-1
    ), False)

def refresh_lj_children(objs, parent):
    """Prune existing descendants after a parent cut, preserving child cuts.

    Child views do not select their parent. In particular, their union must not
    replace it, since the pure-child categories omit mixed-constituent jets.
    Missing indices are a coherence error and must propagate to the caller.
    """
    for child, source in lj_parents.items():
        if source == parent and child in objs:
            objs[child] = objs[child][lj_membership(objs[child], objs[parent])]
            refresh_lj_children(objs, child)

def add_lj_candidates(objs):
    """Add the leading pair of eligible LJs after all typed selections.

    ``ljs`` is the pT-ordered baseline after generic LJ cuts; it remains intact
    for reconstruction diagnostics. Keep jets surviving their typed selection
    (with >=2 muons for muon candidates), then take the leading two in baseline
    order. Later jets can replace rejected jets. Return a complete pair or an
    empty list; extra jets are allowed. Call after all subtype cuts.
    """
    ljs = objs["ljs"]
    mu_candidates = objs["mu_ljs"][objs["mu_ljs"].muon_n >= 2]
    egm_candidates = objs["egm_ljs"][objs["egm_ljs"].muon_n == 0]
    surviving = (lj_membership(ljs, mu_candidates)
                 | lj_membership(ljs, egm_candidates))
    pair = ljs[surviving][:, :2]
    pair = pair[ak.broadcast_arrays(ak.num(pair) == 2, pair.idx)[0]]
    selected = objs.copy()
    selected["candidate_ljs"] = pair
    selected["candidate_mu_ljs"] = pair[pair.muon_n >= 2]
    selected["candidate_egm_ljs"] = pair[pair.muon_n == 0]
    return selected

def with_muon_hit_counts(muons):
    """Muons whose trkNumPixelHits and trkNumTrkLayers hold the hit counts of the inner track.

    LLPNanoAOD fills both columns and is returned as it is. EXONanoAOD and the ntuples made
    from MiniAOD declare them but leave every entry at -1; they carry the counts as
    numberOfValidPixelHits and trackerLayersWithMeasurement instead (0 for a muon without an
    inner track, where LLPNanoAOD has -1; no cut tells the two apart). The format is read
    from the columns the file has, never from their values, since a chunk can hold no muons.
    """
    if "numberOfValidPixelHits" in muons.fields:
        if "trackerLayersWithMeasurement" not in muons.fields:
            raise ValueError("Muon_numberOfValidPixelHits without Muon_trackerLayersWithMeasurement")
        muons["trkNumPixelHits"] = muons.numberOfValidPixelHits
        muons["trkNumTrkLayers"] = muons.trackerLayersWithMeasurement
    elif "trkNumPixelHits" not in muons.fields or "trkNumTrkLayers" not in muons.fields:
        # not AttributeError: the processor reads that as a collection absent from the sample
        raise ValueError("Muon collection has neither Muon_numberOfValidPixelHits (EXONanoAOD) "
                         "nor Muon_trkNumPixelHits and Muon_trkNumTrkLayers (LLPNanoAOD)")
    return muons

def withMass(part, mass):
    return ak.zip(
        {
            "pt": part.pt,
            "eta": part.eta,
            "phi": part.phi,
            "mass": ak.full_like(part.pt, mass),
        },
        with_name="PtEtaPhiMLorentzVector",
    )

# define objects whose definitions don't depend on LJs
preLj_objs = {}
preLj_objs["pvs"]        = lambda evts: evts.PV
preLj_objs["bs"]         = lambda evts: evts.BS
preLj_objs["met"]        = lambda evts: evts.MET
preLj_objs["hlt"]        = lambda evts: evts.HLT
preLj_objs["l1"]         = lambda evts: evts.L1
preLj_objs["electrons"]  = lambda evts: evts.Electron
preLj_objs["photons"]    = lambda evts: evts.Photon
preLj_objs["muons"]      = lambda evts: with_muon_hit_counts(evts.Muon)
preLj_objs["dsaMuons"]   = lambda evts: evts.DSAMuon
# uncut copy of the DSA muon collection. No selection lists it under obj_cuts, so it survives
# the LJ-source cross-cleaning that removes DSA muons sharing a PF muon, and histograms can
# still reach that discarded population at fill time.
preLj_objs["dsaMuonsRaw"] = lambda evts: evts.DSAMuon
preLj_objs["weight"]     = lambda evts: evts.genWeight
preLj_objs["gens"]       = lambda evts: evts.GenPart
preLj_objs["genMus"]     = lambda evts: pid(preLj_objs["gens"](evts), 13)
preLj_objs["genEs"]      = lambda evts: pid(preLj_objs["gens"](evts), 11)
preLj_objs["genAs"]      = lambda evts: pid(preLj_objs["gens"](evts), 32)
preLj_objs["genAs_toMu"] = lambda evts: toPid(preLj_objs["genAs"](evts), 13)
preLj_objs["genAs_toE"]  = lambda evts: toPid(preLj_objs["genAs"](evts), 11)
preLj_objs["rho_PFIso"]  = lambda evts: evts.fixedGridRhoFastjetAll
preLj_objs["jets"]       = lambda evts: evts.Jet
preLj_objs["flags"]       = lambda evts: evts.Flag
preLj_objs["bjets"]      = lambda evts: evts.Jet
# simulation only (absent from data): the pileup truth that the pileup weights use
preLj_objs["pileup"]     = lambda evts: evts.Pileup
# the event number seeds the reproducible JER smearing
preLj_objs["event_number"] = lambda evts: evts.event
# the run number gives the run period of a data event (hists.run_period_code)
preLj_objs["run_number"] = lambda evts: evts.run
# dimuon-vertex tables. They carry vx/vy/vxy but no pt/px/py, so the
# processor's automatic beamspot-dxy step skips them (it requires pt)
preLj_objs["dsaMuonVertex"]    = lambda evts: evts.DSAMuonVertex
preLj_objs["patMuonVertex"]    = lambda evts: evts.PatMuonVertex
preLj_objs["patDsaMuonVertex"] = lambda evts: evts.PatDSAMuonVertex
# loaded only when a requested channel or histogram needs them (see SidmProcessor.__init__)
on_demand_preLj_objs = ("dsaMuonsRaw", "dsaMuonVertex", "patMuonVertex", "patDsaMuonVertex")
# uncut copies of the photon and muon collections for the lepton-jet control samples
# (sidm/studies/systematics/lj_reco_efficiency.md): their probes are found among all
# reconstructed objects, while the lepton jets are built from the cut collections. Loaded only
# when a requested channel or histogram needs them (SidmProcessor.needs_probe_inputs)
preLj_objs["photonsRaw"] = lambda evts: evts.Photon
preLj_objs["muonsRaw"]   = lambda evts: with_muon_hit_counts(evts.Muon)
# the generated primary vertex, for the production radius of the probes in simulation (absent in
# data, where the processor skips it)
preLj_objs["genVtx"]     = lambda evts: evts.GenVtx
# the trigger objects, for the electrons and photons that fire the EGamma reference of the trigger
# study (hists.egamma_object_dR)
preLj_objs["trigObjs"]   = lambda evts: evts.TrigObj
on_demand_probe_objs = ("photonsRaw", "muonsRaw", "genVtx", "trigObjs")
# define objects whose that will be added to objs by the sidm_processor after LJs are clustered
# and LJ cuts are applied. postLj_obj cuts can be applied to these
postLj_objs = {}
postLj_objs_MC = {}
postLj_objs["mu_ljs"]       = lambda objs: yesMu(objs["ljs"])
postLj_objs["egm_ljs"]      = lambda objs: noMu(objs["ljs"])
postLj_objs["pfmu_ljs"]     = lambda objs: noDsa(objs["mu_ljs"])
postLj_objs["dsamu_ljs"]    = lambda objs: noPf(objs["mu_ljs"])
postLj_objs["electron_ljs"] = lambda objs: noPhoton(objs["egm_ljs"])
postLj_objs["photon_ljs"]   = lambda objs: noE(objs["egm_ljs"])
postLj_objs["allMuons"] = lambda objs: ak.concatenate([ ak.with_name(objs["muons"],"PtEtaPhiMLorentzVector"),ak.with_name(objs["dsaMuons"],"PtEtaPhiMLorentzVector")],axis=1)
# Adding the following here since I want the cuts on genMus and genEs to be applied
postLj_objs_MC["genMus_fromA"] = lambda objs: fromPid(objs["genMus"], 32)
postLj_objs_MC["genEs_fromA"]  = lambda objs: fromPid(objs["genEs"],  32)

# define objects that depend on extra parameters determined in hist or cut definitions
derived_objs = {}
derived_objs["n_electron_ljs"] = lambda objs, n: nE(objs["electron_ljs"], n)
derived_objs["n_photon_ljs"]   = lambda objs, n: nPhoton(objs["photon_ljs"], n)
derived_objs["genAs_matched_lj"]        = lambda objs, r: matched(objs["genAs"], objs["ljs"], r)
derived_objs["genAs_toMu_matched_lj"]   = lambda objs, r: matched(objs["genAs_toMu"], objs["ljs"], r)
derived_objs["genAs_toE_matched_lj"]    = lambda objs, r: matched(objs["genAs_toE"], objs["ljs"], r)
derived_objs["genAs_matched_muLj"]      = lambda objs, r: matched(objs["genAs"], objs["mu_ljs"], r)
derived_objs["genAs_toMu_matched_muLj"] = lambda objs, r: matched(objs["genAs_toMu"], objs["mu_ljs"], r)
derived_objs["genAs_matched_egmLj"]     = lambda objs, r: matched(objs["genAs"], objs["egm_ljs"], r)
derived_objs["genAs_toE_matched_egmLj"] = lambda objs, r: matched(objs["genAs_toE"], objs["egm_ljs"], r)
derived_objs["mu_lj_matched_genAs_toMu"]   = lambda objs, r: matched(objs["mu_ljs"], objs["genAs_toMu"], r)
derived_objs["back_to_back_dsa_pairs"]   = lambda objs: (lambda pairs, v1, v2: pairs[np.cos(v1.deltaangle(v2)) <= -0.99])(get_pairs(objs["dsaMuons"]),*ak.unzip(get_pairs(objs["dsaMuons"])))
derived_objs["parallel_dsa_pairs"]   = lambda objs: (lambda pairs, v1, v2: pairs[np.cos(v1.deltaangle(v2)) >= 0.99])(get_pairs(objs["dsaMuons"]),*ak.unzip(get_pairs(objs["dsaMuons"])))

# Gen-level objects that depend on PIDs not present in all samples (signal-only).
# Defined as derived_objs so they're only evaluated when explicitly referenced by a histogram or cut.
# Derive from objs["gens"] (uncut) rather than objs["genMus"]/objs["genEs"] (which are channel-filtered
# by status, breaking the fromPid(., 32) link to the Zd parent).
derived_objs["genA_from_genMus"] = lambda objs: withMass(fromPid(pid(objs["gens"], 13), 32), 0.105658).sum()
derived_objs["genA_from_genEs"]  = lambda objs: withMass(fromPid(pid(objs["gens"], 11), 32), 0.000511).sum()
derived_objs["genBSs"]           = lambda objs: pid(objs["gens"], 35)
derived_objs["genBSs_toA"]       = lambda objs: toPid(derived_objs["genBSs"](objs), 32)
derived_objs["genBS_from_genAs"] = lambda objs: pid(objs["gens"], 32).sum()
# final-state generator photons above 5 GeV, to tell real photons from electrons
derived_objs["genPhotons"] = lambda objs: (lambda g: g[(g.status == 1) & (g.pt > 5)])(pid(objs["gens"], 22))


# Probes of the lepton-jet control samples (sidm/studies/systematics/lj_reco_efficiency.md).
# Each probe carries "passing": whether a selected lepton jet of the type it tests lies within
# dR < 0.2. The probe definitions do not depend on the lepton jets, so the efficiency is the
# fraction of passing probes.
def _alone(probes, objs):
    """The probes with no lepton jet of the signal selection's kinds (in ljs, so pT > 30 GeV and
    |eta| < 2.4, with two or more muons or none) farther than dR = 0.4 from them. An event of the
    signal region holds two such lepton jets, at least one of them away from any probe, so none
    of its probes is kept and region A is never read; the condition is the same for passing and
    failing probes."""
    ljs = objs["ljs"]
    kinds = ljs[(ljs.muon_n >= 2) | (ljs.muon_n == 0)]
    pairs = ak.cartesian({"p": probes, "lj": kinds}, nested=True)
    return probes[~ak.any(pairs.p.delta_r(pairs.lj) > 0.4, axis=-1)]


def zmmg_probe_photons(objs, alone=False, fsr=False):
    """Photons from Z -> mumu gamma, the probes of the egamma-type lepton jets.

    The event has exactly two selected PF muons, of opposite charge, with 35 < m(mumu) < 85 GeV
    (final-state radiation lowers it). A probe is any reconstructed photon with pT > 20 GeV and
    |eta| < 2.4, more than 0.5 in dR from both muons, so that the lepton-jet clustering
    (R = 0.4) keeps it apart from them, and with 60 < m(mumu gamma) < 120 GeV. Fields: m_mmg,
    m(mumu gamma); m_mumu; dR_mu, the dR to the nearer muon. With alone, only the probes without
    another lepton jet (_alone).

    With fsr, the selection of final-state radiation of the Z -> mumu gamma photon studies: both
    muons isolated (relative PF isolation in dR < 0.4 below 0.15, a cone the photon lies outside)
    and m(mumu) + m(mumu gamma) < 180 GeV, which removes photons added to a Z or to a
    non-resonant pair at random; the photon's distance to the nearer muon is left to dR_mu.
    """
    muons = objs["muons"]
    pairs = ak.combinations(muons, 2, fields=["mu0", "mu1"])
    # one pair in events with exactly two muons, none otherwise
    pairs = pairs[ak.broadcast_arrays(ak.num(muons) == 2, pairs.mu0.pt)[0]]
    trip = ak.cartesian({"mm": pairs, "g": objs["photonsRaw"]})
    dimuon = trip.mm.mu0 + trip.mm.mu1
    m_mmg = (dimuon + trip.g).mass
    keep = ((trip.mm.mu0.charge != trip.mm.mu1.charge)
            & (dimuon.mass > 35) & (dimuon.mass < 85)
            & (trip.g.pt > 20) & (abs(trip.g.eta) < 2.4)
            & (trip.g.delta_r(trip.mm.mu0) > 0.5) & (trip.g.delta_r(trip.mm.mu1) > 0.5)
            & (m_mmg > 60) & (m_mmg < 120))
    if fsr:
        keep = keep & ((trip.mm.mu0.pfRelIso04_all < 0.15) & (trip.mm.mu1.pfRelIso04_all < 0.15)
                       & (dimuon.mass + m_mmg < 180))
    probes = trip.g[keep]
    probes["m_mmg"] = m_mmg[keep]
    probes["m_mumu"] = dimuon.mass[keep]
    probes["dR_mu"] = np.minimum(trip.g.delta_r(trip.mm.mu0), trip.g.delta_r(trip.mm.mu1))[keep]
    probes["passing"] = dR(probes, objs["egm_ljs"]) < 0.2
    return _alone(probes, objs) if alone else probes


def zmmg_probe_gen_fsr(probes):
    """Whether each Z -> mumu gamma probe photon is matched (Photon_genPartIdx) to a generated
    photon radiated by a muon, the final-state radiation the control sample selects: a photon whose
    mother is a muon (Pythia, as in DYJetsToLL) or the Z (PHOTOS, as in DYJetsToMuMu, which attaches
    the radiation to the decaying Z; Pythia never does). Simulation only."""
    gen = probes.matched_gen
    mother = gen.parent.pdgId
    return ak.fill_none((gen.pdgId == 22) & ((abs(mother) == 13) | (mother == 23)), False)


def jpsi_probe_dimuons(objs, alone=False, pt_max=None):
    """Muon pairs near the J/psi mass, the probes of the muon-type lepton jets.

    Any two tracker muons of the uncut collection, of opposite charge and with |eta| < 2.4,
    with 2.6 < m < 3.6 GeV (the peak and its sidebands), dR < 0.4 (one lepton-jet cone) and
    pT(mumu) > 20 GeV, below pt_max if given. No other mass is kept. The signal's dark photon
    masses (0.25, 1.2 and 5 GeV) are outside the window, but mismeasured pairs of displaced
    5 GeV dark photons reach it at high pT, which the safety check of the study measures.
    Fields: the pair's four-vector, dR, min_pt, the pT of the softer muon, and mu0 and mu1, the
    two muons. With alone, only the probes without another lepton jet (_alone).
    """
    muons = objs["muonsRaw"]
    muons = muons[muons.isTracker & (abs(muons.eta) < 2.4)]
    pairs = ak.combinations(muons, 2, fields=["mu0", "mu1"])
    dimuon = pairs.mu0 + pairs.mu1
    dr = pairs.mu0.delta_r(pairs.mu1)
    keep = ((pairs.mu0.charge != pairs.mu1.charge) & (dimuon.mass > 2.6) & (dimuon.mass < 3.6)
            & (dr < 0.4) & (dimuon.pt > 20))
    if pt_max is not None:
        keep = keep & (dimuon.pt < pt_max)
    probes = dimuon[keep]
    probes["dR"] = dr[keep]
    probes["min_pt"] = np.minimum(pairs.mu0.pt, pairs.mu1.pt)[keep]
    probes["mu0"], probes["mu1"] = pairs.mu0[keep], pairs.mu1[keep]
    probes["passing"] = dR(probes, objs["mu_ljs"]) < 0.2
    return _alone(probes, objs) if alone else probes


def jpsi_probe_gen(probes, gen_vtx):
    """(matched, rxy) of the J/psi -> mumu probes: whether both muons are matched (Muon_genPartIdx)
    to the muons of one generated J/psi, and the production radius of that J/psi, the transverse
    distance of its vertex from the generated primary vertex (cm; 0 when unmatched). The J/psi
    decays at once, so its muons start where it was made: at the primary vertex, or at the decay
    of a b hadron, a few mm away. gen_vtx is the generated primary vertex of the events of the
    probes, a list of one per event as the processor holds it. Simulation only."""
    g0, g1 = probes.mu0.matched_gen, probes.mu1.matched_gen
    from_jpsi = ak.fill_none((abs(g0.pdgId) == 13) & (abs(g1.pdgId) == 13)
                             & (g0.parent.pdgId == 443)
                             & (g0.genPartIdxMother == g1.genPartIdxMother), False)
    gen_vtx = ak.firsts(gen_vtx)
    rxy = np.hypot(g0.vx - gen_vtx.x, g0.vy - gen_vtx.y)
    return from_jpsi, ak.where(from_jpsi, ak.fill_none(rxy, 0.0), 0.0)


def jpsi_probe_vertex_lxy(probes, vertices, pv):
    """The displacement of each J/psi -> mumu probe in data and simulation: the transverse
    distance (cm) of the fitted vertex of its two muons (vertices: the PatMuonVertex table, whose
    legs are indexed by Muon.idx) from the primary vertex pv (a list of one per event, as the
    processor holds it), -1 when the pair has no valid vertex (the producer keeps converged fits
    with a distance of closest approach under 15 cm)"""
    cart = ak.cartesian({"p": probes, "v": vertices}, nested=True)
    leg1, leg2 = cart.v.originalMuonIdx1, cart.v.originalMuonIdx2
    idx0, idx1 = cart.p.mu0.idx, cart.p.mu1.idx
    match = ((((leg1 == idx0) & (leg2 == idx1)) | ((leg1 == idx1) & (leg2 == idx0)))
             & (cart.v.isDSAMuon1 == 0) & (cart.v.isDSAMuon2 == 0) & (cart.v.isValid == 1))
    vertex = ak.firsts(cart.v[match], axis=-1)
    pv = ak.firsts(pv)
    lxy = np.hypot(vertex.vx - pv.x, vertex.vy - pv.y)
    return ak.fill_none(lxy, -1.0)


def dsa_probe_muons(objs, alone=False):
    """Prompt muons from Z -> mumu, the probes of the DSA-muon reconstruction and selection.

    The tag is a muon of the uncut collection with pT > 30 GeV, |eta| < 2.4, the tight ID and a
    relative PF isolation (dR < 0.4) below 0.15. A probe is another tracker muon of opposite
    charge with pT > 10 GeV, |eta| < 2.4, the same isolation, |dxy| < 0.2 cm and |dz| < 0.5 cm,
    with 71 < m(tag, probe) < 111 GeV (the Z peak, 81 to 101 GeV, and its sidebands). Nothing in
    the probe requires a standalone muon. Every tag and probe pairing counts, so a pair of two
    tags gives two probes (98% of the probes above 30 GeV in Drell-Yan simulation). For an
    event-level decision such as the trigger, the two carry one outcome, so uncertainties that
    take the entries as independent are too small by up to sqrt(2)
    (systematics_study.Z_PAIR_VARIANCE_FACTOR). The field m_tp holds m(tag, probe), and tag_pt
    and tag_eta the tag's pT and eta (the trigger efficiency depends on both muons). With alone,
    only the probes without another lepton jet (_alone).
    """
    muons = objs["muonsRaw"]
    tags = muons[muons.tightId & (muons.pt > 30) & (abs(muons.eta) < 2.4)
                 & (muons.pfRelIso04_all < 0.15)]
    candidates = muons[muons.isTracker & (muons.pt > 10) & (abs(muons.eta) < 2.4)
                       & (muons.pfRelIso04_all < 0.15) & (abs(muons.dxy) < 0.2)
                       & (abs(muons.dz) < 0.5)]
    pairs = ak.cartesian({"t": tags, "p": candidates})
    m_tp = (pairs.t + pairs.p).mass
    keep = (pairs.t.charge != pairs.p.charge) & (m_tp > 71) & (m_tp < 111)
    probes = pairs.p[keep]
    probes["m_tp"] = m_tp[keep]
    probes["tag_pt"], probes["tag_eta"] = pairs.t.pt[keep], pairs.t.eta[keep]
    probes["tag_phi"] = pairs.t.phi[keep]
    return _alone(probes, objs) if alone else probes


# The EGamma cross-check of the trigger efficiency (sidm/studies/systematics/trigger_efficiency.md):
# the electron or photon that fires an EGamma reference is often an egamma-type lepton jet, which
# _alone does not allow. These versions also keep the probes whose only lepton jets of the signal
# kinds away from them are egamma-type, in events that cannot be in the signal region.
SR_MASS_FLOOR = 150.0   # GeV: every region of the signal plane, A to D, has m_LJLJ >= 150 GeV


def egamma_environment(probes, objs, own_lj_allowed):
    """The probes kept for the EGamma reference, with the field "environment": 0 for those of
    _alone, 1 for the others whose event has an egamma-type lepton jet away from them but cannot
    be in the signal region, which needs a lepton jet of two or more muons and m_LJLJ >= 150 GeV:
    - without own_lj_allowed (Z -> mumu), the event has no lepton jet of two or more muons;
    - with own_lj_allowed (J/psi -> mumu, whose pair is itself such a lepton jet), none lies
      farther than dR = 0.4 from the probe, and every pair of lepton jets of the signal kinds has
      a mass below SR_MASS_FLOOR."""
    ljs = objs["ljs"]
    kinds = ljs[(ljs.muon_n >= 2) | (ljs.muon_n == 0)]
    muon_type = ljs[ljs.muon_n >= 2]
    pairs = ak.cartesian({"p": probes, "lj": kinds}, nested=True)
    alone = ~ak.any(pairs.p.delta_r(pairs.lj) > 0.4, axis=-1)
    if own_lj_allowed:
        near = ak.cartesian({"p": probes, "lj": muon_type}, nested=True)
        no_other_muon_lj = ~ak.any(near.p.delta_r(near.lj) > 0.4, axis=-1)
        lj_pairs = ak.combinations(kinds, 2, fields=["a", "b"])
        below_floor = ak.all((lj_pairs.a + lj_pairs.b).mass < SR_MASS_FLOOR, axis=-1)
        sr_free = no_other_muon_lj & ak.broadcast_arrays(below_floor, probes.pt)[0]
    else:
        sr_free = ak.broadcast_arrays(ak.num(muon_type) == 0, probes.pt)[0]
    keep = alone | sr_free
    probes = probes[keep]
    probes["environment"] = ak.values_astype(~alone[keep], np.int32)
    return probes


def dsa_probe_muons_egamma(objs):
    """The Z -> mumu probes of dsa_probe_muons for the EGamma reference (egamma_environment)"""
    return egamma_environment(dsa_probe_muons(objs), objs, own_lj_allowed=False)


def jpsi_probe_dimuons_egamma(objs):
    """The J/psi -> mumu probes of jpsi_probe_dimuons for the EGamma reference
    (egamma_environment)"""
    return egamma_environment(jpsi_probe_dimuons(objs), objs, own_lj_allowed=True)


derived_objs["zmmg_probe_photons"] = zmmg_probe_photons
derived_objs["jpsi_probe_dimuons"] = jpsi_probe_dimuons
derived_objs["dsa_probe_muons"] = dsa_probe_muons
derived_objs["dsa_probe_muons_egamma"] = dsa_probe_muons_egamma
derived_objs["jpsi_probe_dimuons_egamma"] = jpsi_probe_dimuons_egamma
