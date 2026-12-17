"""Define all available histograms

All hists are defined as Histogram objects whose axes are given as a list of Axis objects, which
bundle a hist.axis with a function that defines how the axis will be filled. The underlying
hist.Hists storage is weight unless otherwise specified.
"""

# python
import functools
import math
import importlib
# columnar analysis
import hist
import awkward as ak
import numpy as np
# local
from sidm.tools import histogram as h
from sidm.tools.utilities import delta_phi, dR, lxy, lxyz, lxyz_proper, betagamma, matched, dxy, lepton_dxy_resolution, cosAlpha, nearest_lj_index, get_pairs, dR_outer
from sidm.definitions.objects import (derived_objs, withMass, zmmg_probe_gen_fsr,
                                      jpsi_probe_gen, jpsi_probe_vertex_lxy)
from sidm.definitions.cuts import evt_cut_defs
from sidm.tools.corrections import Corrections
from sidm.definitions.cuts import obj_cut_defs, MET_FILTERS
# always reload local modules to pick up changes during development
importlib.reload(h)



def met_filter_fail_mask(objs):
    """Per event, the bit mask of failed MET filters: bit i is set if MET_FILTERS[i] failed."""
    return sum(ak.values_astype(~objs["flags"][name], np.int64) << i
               for i, name in enumerate(MET_FILTERS))


def mu_lj_dsa_max_pt(objs):
    """Per event, the highest pT of the DSA muons in mu-type LJs; -1 if there is none."""
    return ak.fill_none(ak.max(ak.flatten(objs["mu_ljs"].dsaMuons.pt, axis=2), axis=1), -1)


# define counters
counter_defs = {
    "Total LJs": lambda objs: ak.count(objs["ljs"].pt),
    "Gen As to muons": lambda objs: ak.count(objs["genAs_toMu"].pt),
    "Gen As to electrons": lambda objs: ak.count(objs["genAs_toE"].pt),
    "Matched gen As to muons": lambda objs: ak.count(derived_objs["genAs_toMu_matched_lj"](objs, 0.4).pt),
    "Matched gen As to electrons": lambda objs: ak.count(derived_objs["genAs_toE_matched_lj"](objs, 0.4).pt),
}


# Include exactly antipodal pairs in the last bin of full-range |Delta phi| axes.
# Regular axes exclude their upper edge; this extends pi by one floating-point step.
_ABS_DPHI_MAX = np.nextafter(math.pi, math.inf)


# define default labels and binnings
obj_labels = {
    "electrons": "Electron",
    "photons": "Photon",
    "muons": "PF Muon",
    "dsaMuons": "DSA Muon",
    "ljs": "Lepton Jet",
    "mu_ljs": r"$\mu$-type Lepton Jet",
    "egm_ljs": r"$e\gamma$-type Lepton Jet",
    "genAs": r"$Z_d$",
    "genAs_toMu": r"$Z_d\rightarrow \mu\mu$",
    "genAs_toE": r"$Z_d\rightarrow ee$",
    "pvs": "PV",
    "genMus_fromA": r"Gen $\mu$ (from $Z_d$)",
    "genEs_fromA":  r"Gen $e$ (from $Z_d$)",
    "genBSs_toA":  r"Gen BS (to $Z_d$)",
    "genBS_from_genAs": r"BS (reco from Gen $Z_d$)"
}
attr_labels = {
    "pt": r"$p_T$ (GeV)",
    "eta": r"$\eta$",
    "phi": r"$\phi$",
    "lxy": r"$L_{{xy}}$ (cm) ",
    "dxy": r"$d_0$",
    "mass": "Mass (GeV)",
    "gamma": r"Lorentz Factor $\gamma$",
    "status": "Gen Status (1=Final, 23=Born)",
}
default_binnings = {
    "n":  (10, 0, 10),
    "pt":  (100, 0, 100),
    "eta": (50, -3, 3),
    "phi": (50, -1*math.pi, math.pi),
    "lxy": (100, 0, 100),
    "mass": (100, 0, 1000),
    "gamma": (100, 0, 5000),
    "status": (60, -30, 30),
}


# define convenience functions to simplify creating basic hists
def make_label(obj, attr, absval):
    obj_label = obj_labels.get(obj, obj)
    if attr == "n":
        return f"Number of {obj_label}s"
    attr = attr_labels.get(attr, attr)
    if absval:
        attr = f"|{attr}|"
    return f"{obj_label} {attr}"

def obj_attr(obj, attr, absval=False, nbins=None, xmin=None, xmax=None, label=None):
    (_nbins, _xmin, _xmax) = default_binnings.get(attr, (100, 0, 100))
    nbins = _nbins if nbins is None else nbins
    xmin = _xmin if xmin is None else xmin
    xmax = _xmax if xmax is None else xmax
    label = make_label(obj, attr, absval) if label is None else label
    return h.Histogram.simple_hist(obj, attr, absval, nbins, xmin, xmax, label)

def make_2d(h1, h2):
    return h.Histogram([h1.axes[-1], h2.axes[-1]])

def obj_eta_phi(obj, nbins_x=None, xmin=None, xmax=None, nbins_y=None, ymin=None, ymax=None):
    return make_2d(
        obj_attr(obj, "eta", nbins_x, xmin, xmax),
        obj_attr(obj, "phi", nbins_y, ymin, ymax),
    )

def boost_to_frame(daughter, parent, mass=-1):
    """
    Boosts 'daughter' particles into the rest frame of 'parent' particles.
    Returns the boosted 4-vector array.
    """
    daughter_p4 = ak.zip(
        {"pt": daughter.pt, "eta": daughter.eta, "phi": daughter.phi, "mass": daughter.mass \
         if mass<0 else ak.full_like(daughter.pt, mass)},
        with_name="PtEtaPhiMLorentzVector"
    )
    parent_p4 = ak.zip(
        {"pt": parent.pt, "eta": parent.eta, "phi": parent.phi, "mass": parent.mass},
        with_name="PtEtaPhiMLorentzVector"
    )
    return daughter_p4.boost(-parent_p4.boostvec)

def cos_theta_in_parent_frame(objs, mask, obj_name, mass=-1):
    """
    Calculates the cosine of the angle between the object in the rest frame
    of its parent and the parent's flight direction in the Lab frame.
    """
    import numpy
    parts = objs[obj_name][mask]
    parents = parts.parent
    boosted_parts = boost_to_frame(parts, parents, mass=mass)
    parent_p4 = ak.zip(
        {"pt": parents.pt, "eta": parents.eta, "phi": parents.phi, "mass": parents.mass},
        with_name="PtEtaPhiMLorentzVector"
    )
    deltaangle = boosted_parts.deltaangle(parent_p4)
    return numpy.cos(deltaangle)

def pt_in_parent_frame(objs, mask, obj_name, mass=-1):
    """
    Boosts the object into its parent's rest frame and returns the pT.
    """
    parts = objs[obj_name][mask]
    parents = parts.parent
    boosted_parts = boost_to_frame(parts, parents, mass=mass)
    return boosted_parts.pt

def pt_sorted_in_parent_frame(objs, mask, obj_name, idx, mass=-1):
    """
    Sorts leptons by Lab pT, boosts them to parent frame, and returns pT of the Nth lepton.
    """
    parts = objs[obj_name][mask]
    sort_indices = ak.argsort(parts.pt, axis=-1, ascending=False)
    sorted_parts = parts[sort_indices]
    parents = sorted_parts.parent
    boosted_parts = boost_to_frame(sorted_parts, parents, mass=mass)
    return boosted_parts[:, idx].pt

def lab_pt_ratio(objs, mask, lep_name):
    """
    Returns the ratio of Subleading pT / Leading pT in the Lab Frame.
    Value is always between 0 and 1.
    """
    parts = objs[lep_name][mask]
    sort_indices = ak.argsort(parts.pt, axis=-1, ascending=False)
    sorted_parts = parts[sort_indices]
    leading_pt = sorted_parts[:, 0].pt
    subleading_pt = sorted_parts[:, 1].pt
    return subleading_pt / leading_pt

def decayed_daughter_pairs(objs, mask, obj_name):
    """Dark photons with at least two recorded children, for pairwise daughter quantities."""
    parts = objs[obj_name][mask]
    return parts[ak.num(parts.children, axis=2) >= 2]

def daughters_dR(objs, mask, obj_name):
    """dR between the two daughters of each dark photon (one entry per dark photon)."""
    children = decayed_daughter_pairs(objs, mask, obj_name).children
    return children[:, :, 0].delta_r(children[:, :, 1])

# LJ-source DSA cuts (sidm/configs/selections.yaml, dsaMuons_ljsource_cuts) minus the
# cross-cleaning step, which is the cut that removes DSA muons sharing a PF muon
dsa_ljsource_id_cuts = ("pT > 10 GeV", "|eta| < 2.4", "displaced ID", "eta-phi_veto")

def matched_dsa(objs):
    """Return the DSA muons that DO have a PF-muon partner, and that partner's pT.

    The LJ-source selection cross-cleans DSA muons against PF muons, so by the time
    histograms are filled these muons are already gone from objs["dsaMuons"]. They are
    recovered here from objs["dsaMuonsRaw"], the uncut copy of the collection: the LJ-source
    DSA cuts are applied except the cross-cleaning, and a muon is kept when the nearest
    selected PF muon lies within dR < 0.2.

    Returns (dsa, pf_pt), both jagged per event so event weights broadcast over them the
    same way they do for any other object-level histogram. The result is cached in objs,
    which the processor rebuilds for every channel, so the match is evaluated once per
    channel rather than once per axis.
    """
    cached = objs.get("_matched_dsa")
    if cached is not None:
        return cached
    dsa = objs["dsaMuonsRaw"]
    for cut in dsa_ljsource_id_cuts:
        dsa = dsa[obj_cut_defs["dsaMuons"][cut](objs, dsa)]
    pf, dr = dsa.nearest(objs["muons"], return_metric=True)
    has_pf = ak.fill_none(dr, np.inf) < 0.2
    result = (dsa[has_pf], ak.fill_none(pf.pt, 0.0)[has_pf])
    objs["_matched_dsa"] = result
    return result

def dsa_pf_response(objs):
    """Return pT(DSA) / pT(matched PF muon) for the DSA muons kept by matched_dsa."""
    dsa, pf_pt = matched_dsa(objs)
    return dsa.pt / pf_pt


def _seg_match_removes(dsa, pf):
    """Per (DSA muon, candidate PF partner) pair: True where the LJ-source cross-cleaning
    treats the PF muon as the same physical muon and therefore drops the DSA track.

    This is the exact complement of the dsaMuons cut named "all" in sidm/definitions/cuts.py,
    which keeps a DSA muon when EVERY entry of its good_matched_muons list satisfies

        A = (numMatch < 1) | (dR_outer > 0.1) | (numMatch / nSegments < 0.34)
        B = (numMatch < 1) | (numMatch / nSegments < 1)

    so a single partner failing (A & B) removes the muon. numMatch is the number of muon-system
    segments the DSA track shares with that PF muon (LLPNano branch muonMatchN); nSegments is the
    DSA track's own segment count; dR_outer compares the two outer-track directions.
    """
    frac = pf.numMatch / dsa.nSegments[:, :, None]
    return (pf.numMatch >= 1) & (
        ((dR_outer(dsa[:, :, None], pf) <= 0.1) & (frac >= 0.34)) | (frac >= 1)
    )


def matched_dsa_seg(objs):
    """Return the DSA muons the LJ-source cross-cleaning removes, and their PF partner's pT.

    Same intent as matched_dsa, but the partner is the PF muon the DSA track was actually
    cross-cleaned against -- the segment-based match the selection itself uses -- rather than
    the nearest PF muon within dR < 0.2. Concretely: start from objs["dsaMuonsRaw"] (the uncut
    copy of the collection), apply the LJ-source DSA ID cuts except the cross-cleaning, and keep
    the muons for which at least one entry of good_matched_muons satisfies _seg_match_removes.
    good_matched_muons is the nested list of PF partners the processor attaches to the raw
    collection, already filtered by the channel's own PF-muon cuts, so "partner" here means a
    SELECTED PF muon in exactly the sense the selection means it.

    When more than one partner would remove the muon, the one with the most shared segments is
    reported (ak.argmax, so a tie falls to the lowest muonMatchN slot, i.e. the order the
    LLPNano producer wrote the matches). The cross-cleaning itself needs only one such partner
    and never picks among them, so this tie-break is a choice made here, not one it makes. Two
    further quantities are returned so that choice can be bounded offline rather than assumed:
    the number of partners that would each independently remove the muon (1 for an unambiguous
    match), and the pT of the FEWEST-shared-segment qualifying partner, which is the opposite
    extreme of the same choice. Filling the migration matrix with each in turn brackets the
    response; the multiplicity axis says what fraction of the sample the bracket applies to.

    Returns (dsa, pf_pt, n_partners, pf_pt_fewest), all jagged per event, and caches the result
    in objs the way matched_dsa does: the processor rebuilds objs for every channel, so the
    match is evaluated once per channel rather than once per axis.
    """
    cached = objs.get("_matched_dsa_seg")
    if cached is not None:
        return cached
    dsa = objs["dsaMuonsRaw"]
    for cut in dsa_ljsource_id_cuts:
        dsa = dsa[obj_cut_defs["dsaMuons"][cut](objs, dsa)]
    pf = dsa.good_matched_muons
    removes = _seg_match_removes(dsa, pf)
    has_pf = ak.fill_none(ak.any(removes, axis=2), False)
    # rank only among the partners that would remove the muon; -1 keeps the others out of the max
    rank = ak.where(removes, pf.numMatch, -1)
    idx = ak.argmax(rank, axis=2, keepdims=True)
    pf_pt = ak.fill_none(ak.firsts(pf[idx].pt, axis=2), 0.0)
    # the opposite tie-break: fewest shared segments among the partners that would remove the
    # muon. Non-qualifying partners are pushed above any real numMatch so argmin cannot pick one.
    rem = ak.fill_none(removes, False)
    rank_fewest = ak.where(rem, pf.numMatch, 2**30)
    idx_fewest = ak.argmin(rank_fewest, axis=2, keepdims=True)
    pf_pt_fewest = ak.fill_none(ak.firsts(pf[idx_fewest].pt, axis=2), 0.0)
    n_partners = ak.fill_none(ak.sum(rem, axis=2), 0)
    result = (dsa[has_pf], pf_pt[has_pf], n_partners[has_pf], pf_pt_fewest[has_pf])
    objs["_matched_dsa_seg"] = result
    return result


def dsa_seg_response(objs):
    """Return pT(DSA) / pT(segment-matched PF muon) for the muons kept by matched_dsa_seg."""
    dsa, pf_pt = matched_dsa_seg(objs)[:2]
    return dsa.pt / pf_pt

def mu_lj_muon_count(objs):
    """Per mu-type LJ: number of PF plus DSA muon constituents."""
    return objs["mu_ljs"].pfMu_n + objs["mu_ljs"].dsaMu_n

def mu_lj_mumu_dr(objs):
    """Per mu-type LJ: dR between its two highest-pT muons, PF and DSA constituents pooled;
    -1 for a single-muon LJ."""
    muons = objs["mu_ljs"].muons
    muons = muons[ak.argsort(muons.pt, axis=-1, ascending=False)]
    lead = ak.pad_none(muons, 2, axis=-1)
    return ak.fill_none(lead[..., 0].delta_r(lead[..., 1]), -1)

def mu_lj_gen_a_lxy(objs, r=0.4):
    """Per mu-type LJ: Lxy (cm) of the nearest genAs_toMu in dR, required within r; -1 for an
    LJ with no such gen dark photon."""
    gen_a, dr_gen = objs["mu_ljs"].nearest(objs["genAs_toMu"], return_metric=True)
    return ak.fill_none(ak.where(dr_gen < r, lxy(gen_a), -1), -1)

def mu_lj_gen_a_mumu_dr(objs, r=0.4):
    """Per mu-type LJ: dR between the two daughter muons of the gen dark photon matched as in
    mu_lj_gen_a_lxy, from their momenta as generated. The daughters are that dark photon's own
    children (by mother index), so in a 4Mu event they are never the other dark photon's muons.
    -1 for an LJ with no matched dark photon or one with fewer than two children."""
    gen_a, dr_gen = objs["mu_ljs"].nearest(objs["genAs_toMu"], return_metric=True)
    daughters = ak.pad_none(gen_a.children, 2, axis=-1)
    dr_daughters = daughters[:, :, 0].delta_r(daughters[:, :, 1])
    return ak.fill_none(ak.where(dr_gen < r, dr_daughters, -1), -1)

def gen_a_soft_pt(gen_a):
    """Generated pT of the softer of a dark photon's first two children (as daughters_dR pairs
    them); None for a dark photon with fewer than two children."""
    daughters = ak.pad_none(gen_a.children, 2, axis=-1)
    return np.minimum(daughters[:, :, 0].pt, daughters[:, :, 1].pt)

def gen_a_in_acc(gen_a):
    """1 if both of a dark photon's first two children have |eta| < 2.4, else 0; None for a
    dark photon with fewer than two children."""
    daughters = ak.pad_none(gen_a.children, 2, axis=-1)
    both = (abs(daughters[:, :, 0].eta) < 2.4) & (abs(daughters[:, :, 1].eta) < 2.4)
    return ak.values_astype(both, np.int32)

def gen_a_to_mu_lj_eff_axis(objs, mask, quantity, r=0.4):
    """Per genAs_toMu with at least two children (the population of daughters_dR): whether a
    mu-type LJ lies within r (the match of derived_objs["genAs_toMu_matched_muLj"]), its Lxy,
    the softer daughter's pT, the daughters' acceptance flag, or the dark photon's own pT or
    |eta|."""
    gen_a = decayed_daughter_pairs(objs, mask, "genAs_toMu")
    if quantity == "matched":
        return ak.values_astype(dR(gen_a, objs["mu_ljs"][mask]) < r, np.int32)
    if quantity == "lxy":
        return lxy(gen_a)
    if quantity == "soft_pt":
        return gen_a_soft_pt(gen_a)
    if quantity == "in_acc":
        return gen_a_in_acc(gen_a)
    if quantity == "pt":
        return gen_a.pt
    if quantity == "abs_eta":
        return abs(gen_a.eta)
    raise ValueError(quantity)

def mu_lj_gen_a_soft_pt(objs, r=0.4):
    """Per mu-type LJ: generated pT of the softer daughter muon of the dark photon matched as in
    mu_lj_gen_a_lxy; -1 for an LJ with no matched dark photon or one with fewer than two
    children."""
    gen_a, dr_gen = objs["mu_ljs"].nearest(objs["genAs_toMu"], return_metric=True)
    return ak.fill_none(ak.where(dr_gen < r, gen_a_soft_pt(gen_a), -1), -1)

def mu_lj_gen_a_in_acc(objs, r=0.4):
    """Per mu-type LJ: 1 if both daughter muons of the matched dark photon have |eta| < 2.4,
    0 if not, -1 for an LJ with no matched dark photon or one with fewer than two children."""
    gen_a, dr_gen = objs["mu_ljs"].nearest(objs["genAs_toMu"], return_metric=True)
    return ak.fill_none(ak.where(dr_gen < r, gen_a_in_acc(gen_a), -1), -1)

# Histograms that read mu_ljs.vtx_chi2 or objs["dsaMuonsRaw"]. SidmProcessor loads dsaMuonsRaw
# and the dimuon-vertex tables, and computes vtx_chi2, only when a requested histogram is listed
# here or a requested channel cuts on vtx_chi2. tests/test_vtx_chi2_inputs.py checks the list.
vtx_chi2_or_raw_dsa_hists = {
    # the dimuon-vertex table and the uncut DSA muons of the control samples
    "lj_cr_jpsi_vertex_probes_alone", "dsa_cr_z_probes_alone", "dsa_cr_jpsi_probes_alone",
    "lj_cr_jpsi_vertex_probes_alone_sf", "dsa_cr_z_probes_alone_sf", "dsa_cr_jpsi_probes_alone_sf",
    "mu_lj_vtx_chi2", "mu_lj_vtx_chi2_log",
    "dsaPfMatch_ptPf_ptDsa", "dsaPfMatch_response_relPtErr", "dsaPfMatch_response_abseta",
    "dsaPfMatch_response_nHits", "dsaPfMatch_ptPf_ptDsa_abseta", "dsaPfMatch_ptPf_ptDsa_nHits",
    "dsaSegMatch_ptPf_ptDsa", "dsaSegMatch_ptPf_ptDsa_abseta", "dsaSegMatch_ptPf_ptDsa_nHits",
    "dsaSegMatch_response_abseta", "dsaSegMatch_response_nHits", "dsaSegMatch_response_relPtErr",
    "dsaSegMatch_ptPf_ptDsa_nPartners", "dsaSegMatch_ptPfFewest_ptDsa",
    "dsaSegMatch_ptDsa_absdxyBS_nHits", "dsaSegMatch_ptDsa_nDTHits_nHits",
    "mu_lj_vtxChi2_muonN_genA_lxy", "mu_lj_vtxChi2_muonN_mumu_dR",
    "mu_lj_vtxChi2_genA_lxy_mumu_dR", "mu_lj_vtxChi2_genA_lxy_genMuMu_dR",
    "mu_lj_vtxOutcome_muonN_genA_lxy_dR_softPt_acc",
}

# The histograms of the lepton-jet control samples read the uncut photon and muon copies
# (objects.on_demand_probe_objs), which SidmProcessor loads only when one of these histograms
# is requested or a requested channel has a probe cut.
probe_hists = {"lj_cr_zmmg_probes", "lj_cr_jpsi_probes", "lj_cr_zmmg_probes_alone",
               "lj_cr_jpsi_probes_alone", "lj_cr_zmmg_fsr_probes_alone",
               "lj_cr_jpsi_vertex_probes_alone", "lj_cr_zmmg_probes_alone_gen",
               "lj_cr_zmmg_fsr_probes_alone_gen", "lj_cr_jpsi_probes_alone_gen",
               "dsa_cr_z_probes_alone", "dsa_cr_jpsi_probes_alone",
               "lj_cr_jpsi_probes_alone_sf", "lj_cr_jpsi_vertex_probes_alone_sf",
               "lj_cr_zmmg_fsr_probes_alone_sf", "dsa_cr_z_probes_alone_sf",
               "dsa_cr_jpsi_probes_alone_sf", "lj_cr_zmmg_fsr_probes_alone_seed",
               "trigger_z_probes_alone", "trigger_jpsi_probes_alone",
               "trigger_z_probes_egamma", "trigger_jpsi_probes_egamma"}


def zmmg_probe_hist(alone=False, fsr=False, gen=False, sf=False):
    """The probe histogram of the Z -> mumu gamma control sample (objects.zmmg_probe_photons):
    one entry per probe, passing when a selected egamma-type lepton jet lies within dR < 0.2.

    fsr selects final-state radiation (zmmg_probe_photons with fsr) and adds the photon's dR to
    the nearer muon. gen, for simulation only, adds whether the photon is matched to a generated
    photon radiated by a muon (objects.zmmg_probe_gen_fsr), the truth that checks the sideband
    subtraction, and keeps of m(mumu gamma) only the bins of the peak and the sidebands. sf adds
    the sf axis of the scale factors of the lepton jet that makes a probe pass (lj_probe_sf).
    """
    def probes(objs, mask):
        return derived_objs["zmmg_probe_photons"](objs, alone, fsr)[mask]
    mass_axis = (hist.axis.Variable([60, 75, 85, 95, 105, 120], name="m_mmg",
                                    label=r"$m(\mu\mu\gamma)$ (GeV)") if gen else
                 hist.axis.Regular(12, 60, 120, name="m_mmg", label=r"$m(\mu\mu\gamma)$ (GeV)"))
    extra = []
    if fsr:
        extra.append(h.Axis(hist.axis.Variable([0.5, 0.8, 1.2, 2.0, 7.0], name="probe_dR_mu",
                                               label=r"$\Delta R$ (probe photon, nearer muon)"),
                            lambda objs, mask: probes(objs, mask).dR_mu))
    if gen:
        extra.append(h.Axis(hist.axis.Integer(0, 2, name="gen_fsr", underflow=False, overflow=False,
                                              label="Probe matched to a generated FSR photon"),
                            lambda objs, mask: ak.values_astype(
                                zmmg_probe_gen_fsr(probes(objs, mask)), np.int32)))
    return h.Histogram(
        extra + [
            h.Axis(hist.axis.Variable([20, 25, 30, 35, 40, 50, 60, 80, 120], name="probe_pt",
                                      label=r"Probe photon $p_T$ (GeV)"),
                   lambda objs, mask: probes(objs, mask).pt),
            h.Axis(hist.axis.Variable([0, 0.8, 1.4442, 1.566, 2.0, 2.4], name="probe_abseta",
                                      label=r"Probe photon $|\eta|$"),
                   lambda objs, mask: abs(probes(objs, mask).eta)),
            h.Axis(hist.axis.Variable([0, 0.5, 0.8, 0.9, 0.94, 1.0], name="probe_r9",
                                      label=r"Probe photon $R_9$"),
                   lambda objs, mask: probes(objs, mask).r9),
            h.Axis(hist.axis.Integer(0, 2, name="probe_pixelSeed", label="Probe photon pixel seed",
                                     underflow=False, overflow=False),
                   lambda objs, mask: ak.values_astype(probes(objs, mask).pixelSeed, np.int32)),
            h.Axis(mass_axis, lambda objs, mask: probes(objs, mask).m_mmg),
            h.Axis(hist.axis.Integer(0, 2, name="passing", underflow=False, overflow=False,
                                     label=r"Probe matched to a selected $e\gamma$-type lepton jet"),
                   lambda objs, mask: ak.values_astype(probes(objs, mask).passing, np.int32)),
        ],
        entry_factors=(LJ_SF_CATEGORIES,
                       lambda objs, mask: lj_probe_sf(objs, mask, probes(objs, mask), "egm_ljs"))
        if sf else None,
    )


# the cuts of the lepton-jet photons (selections.yaml, ljsource_cuts) apart from the pixel-seed
# veto and the dR veto against electrons, which zmmg_probe_seed_hist keeps as axes of their own
LJ_PHOTON_ID_CUTS = ("pT > 20 GeV", "|eta| < 2.5", "Custom Cutbased", "eta-phi_veto")


def probe_photon_cut(electrons, probes, cut):
    """One cut of the lepton-jet photons (cuts.obj_cut_defs) evaluated on probe photons from the
    uncut collection: the cut reads them as objs["photons"], and the selected electrons for the
    dR veto. Returned as bool jagged like probes, since a cut built from Python lists (Custom
    Cutbased) has an unknown type in a chunk without probes"""
    passed = obj_cut_defs["photons"][cut]({"photons": probes, "electrons": electrons})
    return ak.unflatten(np.asarray(ak.flatten(passed), dtype=bool), ak.num(probes))


def zmmg_probe_seed_hist():
    """The FSR probes of the Z -> mumu gamma control sample (objects.zmmg_probe_photons, alone,
    FSR selection) for the pixel-seed veto of the lepton-jet photons: whether the probe has a
    pixel seed, whether it passes the other cuts of the lepton-jet photons (LJ_PHOTON_ID_CUTS),
    whether a selected electron lies within dR < 0.025 (the dR veto, which hands the deposit to
    the electron), and what the egamma-type lepton jet that makes it pass is made of
    (lj_composition; -1 for a failing probe). It tells whether a photon that fails the veto still
    makes a lepton jet through an electron, which a scale factor per photon does not describe.
    Simulation only: gen_fsr reads the generator record."""
    def probes(objs, mask):
        return derived_objs["zmmg_probe_photons"](objs, True, True)[mask]

    def photon_id(objs, mask):
        p = probes(objs, mask)
        passed = p.pt > 0
        for cut in LJ_PHOTON_ID_CUTS:
            passed = passed & probe_photon_cut(objs["electrons"][mask], p, cut)
        return ak.values_astype(passed, np.int32)

    def electron_near(objs, mask):
        veto = probe_photon_cut(objs["electrons"][mask], probes(objs, mask), "Photon DR Veto 0p025")
        return ak.values_astype(~veto, np.int32)

    def composition(objs, mask, which):
        return lj_composition(probes(objs, mask), objs["egm_ljs"][mask])[which]

    def flag(name, label, fill):
        return h.Axis(hist.axis.Integer(0, 2, name=name, label=label, underflow=False, overflow=False), fill)

    return h.Histogram([
        flag("gen_fsr", "Probe matched to a generated FSR photon",
             lambda objs, mask: ak.values_astype(zmmg_probe_gen_fsr(probes(objs, mask)), np.int32)),
        h.Axis(hist.axis.Variable([20, 30, 40, 60, 120], name="probe_pt", label=r"Probe photon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable([0, 1.4442, 1.566, 2.4], name="probe_abseta", label=r"Probe photon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable([0, 0.94, 1.5], name="probe_r9", label=r"Probe photon $R_9$"),
               lambda objs, mask: probes(objs, mask).r9),
        flag("probe_pixelSeed", "Probe photon pixel seed",
             lambda objs, mask: ak.values_astype(probes(objs, mask).pixelSeed, np.int32)),
        flag("probe_photon_id", "Probe passes the other lepton-jet photon cuts", photon_id),
        flag("probe_electron_near", r"Selected electron within $\Delta R < 0.025$ of the probe", electron_near),
        h.Axis(hist.axis.Variable([75, 85, 95, 105], name="m_mmg", label=r"$m(\mu\mu\gamma)$ (GeV)"),
               lambda objs, mask: probes(objs, mask).m_mmg),
        h.Axis(hist.axis.Integer(-1, 3, name="lj_photons", underflow=False,
                                 label="Photons of the lepton jet that makes the probe pass (-1: none)"),
               lambda objs, mask: composition(objs, mask, 0)),
        h.Axis(hist.axis.Integer(-1, 3, name="lj_electrons", underflow=False,
                                 label="Electrons of the lepton jet that makes the probe pass (-1: none)"),
               lambda objs, mask: composition(objs, mask, 1)),
    ])


def jpsi_probe_hist(alone=False, pt_max=None, sf=False):
    """The probe histogram of the J/psi -> mumu control sample (objects.jpsi_probe_dimuons):
    one entry per probe, passing when a selected muon-type lepton jet lies within dR < 0.2; sf
    adds the sf axis of the scale factors of that lepton jet (lj_probe_sf)"""
    def probes(objs, mask):
        return derived_objs["jpsi_probe_dimuons"](objs, alone, pt_max)[mask]
    return h.Histogram(
        [
            h.Axis(hist.axis.Variable([20, 30, 40, 50, 60, 80, 100, 150, 300], name="probe_pt",
                                      label=r"Probe dimuon $p_T$ (GeV)"),
                   lambda objs, mask: probes(objs, mask).pt),
            h.Axis(hist.axis.Variable([0, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2, 0.4],
                                      name="probe_dR", label=r"Probe $\Delta R(\mu, \mu)$"),
                   lambda objs, mask: probes(objs, mask).dR),
            h.Axis(hist.axis.Variable([0, 0.9, 1.2, 2.4], name="probe_abseta",
                                      label=r"Probe dimuon $|\eta|$"),
                   lambda objs, mask: abs(probes(objs, mask).eta)),
            h.Axis(hist.axis.Variable([0, 10, 26, 13000], name="probe_min_pt",
                                      label=r"Softer probe muon $p_T$ (GeV)"),
                   lambda objs, mask: probes(objs, mask).min_pt),
            h.Axis(hist.axis.Regular(20, 2.6, 3.6, name="m_mumu", label=r"$m(\mu\mu)$ (GeV)"),
                   lambda objs, mask: probes(objs, mask).mass),
            h.Axis(hist.axis.Integer(0, 2, name="passing", underflow=False, overflow=False,
                                     label=r"Probe matched to a selected $\mu$-type lepton jet"),
                   lambda objs, mask: ak.values_astype(probes(objs, mask).passing, np.int32)),
        ],
        entry_factors=(LJ_SF_CATEGORIES,
                       lambda objs, mask: lj_probe_sf(objs, mask, probes(objs, mask), "mu_ljs"))
        if sf else None,
    )



# axes shared by the J/psi -> mumu probe histograms below (objects.jpsi_probe_dimuons)
JPSI_PT_EDGES = [20, 30, 40, 50, 60, 80, 100, 150, 300]
JPSI_DR_EDGES = [0, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2, 0.4]
JPSI_ABSETA_EDGES = [0, 0.9, 1.2, 2.4]
# the peak (2.9 to 3.3 GeV) and the sidebands of systematics_study.LJ_CR, for the histograms
# that need no finer mass binning
JPSI_WINDOW_EDGES = [2.6, 2.9, 3.3, 3.6]


def jpsi_gen_probe_hist(alone=False):
    """The J/psi -> mumu probes in simulation with their generator truth (objects.jpsi_probe_gen):
    whether both muons come from one generated J/psi, and its production radius, the distance of
    its vertex from the generated primary vertex. Unmatched probes sit at gen_match 0 and radius
    0. The passing fraction against the radius is the efficiency against the displacement, and
    the matched probes check the sideband subtraction."""
    def probes(objs, mask):
        return derived_objs["jpsi_probe_dimuons"](objs, alone)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable(JPSI_PT_EDGES, name="probe_pt", label=r"Probe dimuon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable(JPSI_DR_EDGES, name="probe_dR", label=r"Probe $\Delta R(\mu, \mu)$"),
               lambda objs, mask: probes(objs, mask).dR),
        h.Axis(hist.axis.Variable(JPSI_ABSETA_EDGES, name="probe_abseta", label=r"Probe dimuon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable(JPSI_WINDOW_EDGES, name="m_mumu", label=r"$m(\mu\mu)$ (GeV)"),
               lambda objs, mask: probes(objs, mask).mass),
        h.Axis(hist.axis.Integer(0, 2, name="passing", underflow=False, overflow=False,
                                 label=r"Probe matched to a selected $\mu$-type lepton jet"),
               lambda objs, mask: ak.values_astype(probes(objs, mask).passing, np.int32)),
        h.Axis(hist.axis.Integer(0, 2, name="gen_match", underflow=False, overflow=False,
                                 label="Both muons from one generated J/psi"),
               lambda objs, mask: ak.values_astype(jpsi_probe_gen(probes(objs, mask), objs["genVtx"][mask])[0],
                                                   np.int32)),
        h.Axis(hist.axis.Variable([0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5],
                                  name="gen_rxy", label="Generated J/psi production radius (cm)"),
               lambda objs, mask: jpsi_probe_gen(probes(objs, mask), objs["genVtx"][mask])[1]),
    ])


def jpsi_vertex_probe_hist(alone=False, sf=False):
    """The J/psi -> mumu probes against the displacement of their fitted dimuon vertex
    (objects.jpsi_probe_vertex_lxy), in data and simulation; pairs without a valid vertex fill
    the underflow. sf adds the sf axis of the scale factors of the lepton jet that makes a probe
    pass (lj_probe_sf)."""
    def probes(objs, mask):
        return derived_objs["jpsi_probe_dimuons"](objs, alone)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable(JPSI_PT_EDGES, name="probe_pt", label=r"Probe dimuon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable(JPSI_ABSETA_EDGES, name="probe_abseta", label=r"Probe dimuon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Regular(20, 2.6, 3.6, name="m_mumu", label=r"$m(\mu\mu)$ (GeV)"),
               lambda objs, mask: probes(objs, mask).mass),
        h.Axis(hist.axis.Integer(0, 2, name="passing", underflow=False, overflow=False,
                                 label=r"Probe matched to a selected $\mu$-type lepton jet"),
               lambda objs, mask: ak.values_astype(probes(objs, mask).passing, np.int32)),
        h.Axis(hist.axis.Variable([0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 15], name="vtx_lxy",
                                  label=r"Dimuon vertex $L_{xy}$ (cm)"),
               lambda objs, mask: jpsi_probe_vertex_lxy(probes(objs, mask), objs["patMuonVertex"][mask],
                                                        objs["pvs"][mask])),
    ], entry_factors=(LJ_SF_CATEGORIES,
                      lambda objs, mask: lj_probe_sf(objs, mask, probes(objs, mask), "mu_ljs"))
       if sf else None)


def selected_raw_dsa(objs):
    """The DSA muons passing the LJ-source DSA cuts except the cross-cleaning
    (dsa_ljsource_id_cuts), from the uncut copy: the cross-cleaning removes the DSA muon of a
    prompt muon in favour of its PF muon, so the prompt DSA muons are kept only here. Cached in
    objs, as in matched_dsa."""
    cached = objs.get("_selected_raw_dsa")
    if cached is not None:
        return cached
    dsa = objs["dsaMuonsRaw"]
    for cut in dsa_ljsource_id_cuts:
        dsa = dsa[obj_cut_defs["dsaMuons"][cut](objs, dsa)]
    objs["_selected_raw_dsa"] = dsa
    return dsa


def trigger_axes(probes):
    """Per-probe axes of the triggers of the DSA-muon study: the analysis triggers (DoubleL2Mu,
    which need a standalone muon on both legs, so they bias the DSA reconstruction of a probe),
    IsoMu24 (a single isolated muon, which the tag can fire alone) and Mu37_TkMu27 (whose second
    leg needs only a tracker muon), each 0 or 1. probes(objs, mask) gives the probes."""
    def flag(get):
        return lambda objs, mask: ak.values_astype(
            ak.broadcast_arrays(get(objs)[mask], probes(objs, mask).pt)[0], np.int32)
    return [
        h.Axis(hist.axis.Integer(0, 2, name="trig_analysis", underflow=False, overflow=False,
                                 label="Analysis triggers"),
               flag(lambda objs: evt_cut_defs["pass triggers"](objs))),
        h.Axis(hist.axis.Integer(0, 2, name="trig_isomu24", underflow=False, overflow=False,
                                 label="HLT_IsoMu24"),
               flag(lambda objs: objs["hlt"].IsoMu24)),
        h.Axis(hist.axis.Integer(0, 2, name="trig_tkmu", underflow=False, overflow=False,
                                 label="HLT_Mu37_TkMu27"),
               flag(lambda objs: objs["hlt"].Mu37_TkMu27)),
    ]


def dsa_z_probe_hist(alone=False, sf=False):
    """The prompt muons of Z -> mumu (objects.dsa_probe_muons), passing when a DSA muon of
    selected_raw_dsa lies within dR < 0.2: the DSA-muon reconstruction and selection efficiency
    of prompt muons. probe_tight tells probes passing the tight ID, which itself needs muon
    stations, apart. sf adds the sf axis of the scale factor of that DSA muon (dsa_probe_sf)."""
    def probes(objs, mask):
        return derived_objs["dsa_probe_muons"](objs, alone)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable([10, 20, 30, 40, 50, 60, 80, 120, 200], name="probe_pt",
                                  label=r"Probe muon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable([0, 0.9, 1.2, 2.1, 2.4], name="probe_abseta",
                                  label=r"Probe muon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable([71, 81, 101, 111], name="m_tp", label=r"$m$(tag, probe) (GeV)"),
               lambda objs, mask: probes(objs, mask).m_tp),
        h.Axis(hist.axis.Integer(0, 2, name="probe_tight", underflow=False, overflow=False,
                                 label="Probe passes the tight ID"),
               lambda objs, mask: ak.values_astype(probes(objs, mask).tightId, np.int32)),
        h.Axis(hist.axis.Integer(0, 2, name="passing", underflow=False, overflow=False,
                                 label="Probe matched to a selected DSA muon"),
               lambda objs, mask: ak.values_astype(
                   dR(probes(objs, mask), selected_raw_dsa(objs)[mask]) < 0.2, np.int32)),
    ] + trigger_axes(probes),
        entry_factors=(DSA_SF_CATEGORIES, lambda objs, mask: dsa_probe_sf(objs, mask, probes(objs, mask)))
        if sf else None)


def jpsi_dsa_count(probes, dsa):
    """Number of distinct DSA muons (of dsa) matched within dR < 0.2 to the two muons of each
    J/psi -> mumu probe, 0 to 2: 1 when one DSA muon is the nearest to both"""
    d0 = probes.mu0.nearest(dsa, threshold=0.2)
    d1 = probes.mu1.nearest(dsa, threshold=0.2)
    has0, has1 = ~ak.is_none(d0, axis=1), ~ak.is_none(d1, axis=1)
    distinct = ak.fill_none(d0.idx != d1.idx, True)
    return ak.values_astype(has0, np.int32) + ak.values_astype(has1 & (~has0 | distinct), np.int32)


def dsa_jpsi_probe_hist(alone=False, sf=False):
    """The J/psi -> mumu probes (objects.jpsi_probe_dimuons) against the number of their muons
    with a DSA muon of selected_raw_dsa (jpsi_dsa_count): the DSA reconstruction of two collimated
    prompt muons. sf adds the sf axis of the product of the scale factors of those DSA muons
    (dsa_pair_sf)."""
    def probes(objs, mask):
        return derived_objs["jpsi_probe_dimuons"](objs, alone)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable(JPSI_PT_EDGES, name="probe_pt", label=r"Probe dimuon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable(JPSI_DR_EDGES, name="probe_dR", label=r"Probe $\Delta R(\mu, \mu)$"),
               lambda objs, mask: probes(objs, mask).dR),
        h.Axis(hist.axis.Variable(JPSI_ABSETA_EDGES, name="probe_abseta", label=r"Probe dimuon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable(JPSI_WINDOW_EDGES, name="m_mumu", label=r"$m(\mu\mu)$ (GeV)"),
               lambda objs, mask: probes(objs, mask).mass),
        h.Axis(hist.axis.Integer(0, 3, name="n_dsa", underflow=False, overflow=False,
                                 label="Probe muons matched to a selected DSA muon"),
               lambda objs, mask: jpsi_dsa_count(probes(objs, mask), selected_raw_dsa(objs)[mask])),
    ] + trigger_axes(probes)[:1],
        entry_factors=(DSA_SF_CATEGORIES, lambda objs, mask: dsa_pair_sf(objs, mask, probes(objs, mask)))
        if sf else None)


# The trigger efficiency (sidm/studies/systematics/trigger_efficiency.md). The analysis triggers
# ("pass triggers" in cuts.py) need two standalone (L2) muons, and the ntuples hold no trigger
# object of their legs, so the efficiency is measured per event: in the signal without the trigger
# (channels SR_2mu2e_noTrigger and SR_4mu_noTrigger, simulation only), and in Z -> mumu and
# J/psi -> mumu events against a reference trigger (trigger_axes), in data and simulation.
TRIGGER_ABSETA_EDGES = [0, 0.9, 1.2, 2.0, 2.4]  # 2.0: the acceptance of the 23 GeV paths


def has_two_lj_muons(objs):
    """Events whose muon-type lepton jets hold at least two muons, PF or DSA"""
    return ak.num(ak.flatten(objs["mu_ljs"].muons, axis=2), axis=1) >= 2


def trigger_lj_muons(objs, mask):
    """The two highest-pT muons, PF or DSA, of the muon-type lepton jets of the events of mask
    (has_two_lj_muons), the muons the analysis triggers fire on in the signal: lead and sub (the
    two muons), dR between them, and n_mu, the number of muons in all muon-type lepton jets"""
    muons = ak.flatten(objs["mu_ljs"][mask].muons, axis=2)
    muons = muons[ak.argsort(muons.pt, axis=-1, ascending=False)]
    lead, sub = muons[:, 0], muons[:, 1]
    return {"lead": lead, "sub": sub, "dR": lead.delta_r(sub), "n_mu": ak.num(muons, axis=1)}


def trigger_gen_displacement(objs, mask):
    """(lxy, d0) of the events of mask in the signal: the largest transverse decay length (cm) of
    the dark photons that decay to muons, and the largest |d0| (cm) of their muons, the transverse
    distance of closest approach of each generated muon's direction of flight to the dark photon's
    production point (the primary vertex). EXO-21-006 gives its displacement corrections of the
    trigger efficiency against this d0. Simulation only."""
    dark = decayed_daughter_pairs(objs, mask, "genAs_toMu")
    mus = dark.children
    d0 = abs(-(mus.vx - dark.vx) * mus.py + (mus.vy - dark.vy) * mus.px) / mus.pt
    return ak.max(lxy(dark), axis=1), ak.max(ak.max(d0, axis=2), axis=1)


def trigger_sf_inputs(objs):
    """The inputs of the trigger corrections (sidm/configs/corrections.yaml, kind trigger) for
    every event of objs, as numpy arrays keyed by the input names of their correctionlib file:
    n_mu_ljs, the muon-type lepton jets of the candidate pair (2 for a 4mu pair, 1 for a 2mu2e
    pair, 0 without a pair or for two egamma-type ones); abseta_1 and abseta_2, the |eta| of the two
    lepton jets of a 4mu pair, or of the muon-type and the egamma-type one of a 2mu2e pair (0
    without); and gen_d0, the largest generated |d0| (cm) of the muons of the dark photons
    (trigger_gen_displacement; 0 without them, as in the background). The trigger fires on the
    muons, so the |eta| of their lepton jets stands for theirs."""
    n_events = len(objs["hlt"])
    if "candidate_mu_ljs" in objs:
        mu, egm = objs["candidate_mu_ljs"], objs["candidate_egm_ljs"]
        n_mu = ak.num(mu, axis=1)
        mu, egm = ak.pad_none(mu, 2, axis=1), ak.pad_none(egm, 1, axis=1)
        abseta_1 = abs(mu[:, 0].eta)
        abseta_2 = ak.where(n_mu == 2, abs(mu[:, 1].eta), abs(egm[:, 0].eta))
    else:   # a channel without lepton jets has no pair
        n_mu = np.zeros(n_events, dtype=np.int64)
        abseta_1 = abseta_2 = np.zeros(n_events)
    if "genAs_toMu" in objs:
        gen_d0 = trigger_gen_displacement(objs, slice(None))[1]
    else:   # a sample without generated dark photons
        gen_d0 = np.zeros(n_events)

    def column(values, dtype):
        return np.asarray(ak.to_numpy(ak.fill_none(values, 0)), dtype=dtype)
    return {"n_mu_ljs": column(n_mu, np.int64), "abseta_1": column(abseta_1, np.float64),
            "abseta_2": column(abseta_2, np.float64), "gen_d0": column(gen_d0, np.float64)}


def trigger_flag(objs, mask):
    """The analysis triggers, 0 or 1 per event of mask"""
    return ak.values_astype(evt_cut_defs["pass triggers"](objs)[mask], np.int32)


def trigger_sr_muons_hist():
    """The analysis triggers in the signal without them, against the two leading lepton-jet muons
    (trigger_lj_muons): their |eta| (the 23 GeV paths reach |eta| = 2.0, the 25 GeV ones 2.4), the
    pT of the softer one, their dR (the two muons of one dark photon are collimated) and the number
    of lepton-jet muons. The efficiency is the fraction of events at trig_analysis = 1."""
    def muons(objs, mask):
        return trigger_lj_muons(objs, mask)
    return h.Histogram([
        h.Axis(hist.axis.Integer(0, 2, name="trig_analysis", underflow=False, overflow=False,
                                 label="Analysis triggers"), trigger_flag),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="lead_abseta", label=r"Leading muon $|\eta|$"),
               lambda objs, mask: abs(muons(objs, mask)["lead"].eta)),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="sub_abseta", label=r"Second muon $|\eta|$"),
               lambda objs, mask: abs(muons(objs, mask)["sub"].eta)),
        h.Axis(hist.axis.Variable([0, 23, 26, 30, 35, 40, 50, 75, 100, 200], name="sub_pt",
                                  label=r"Second muon $p_T$ (GeV)"),
               lambda objs, mask: muons(objs, mask)["sub"].pt),
        h.Axis(hist.axis.Variable([0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.4, 1, 3], name="mumu_dR",
                                  label=r"$\Delta R(\mu, \mu)$ of the two leading muons"),
               lambda objs, mask: muons(objs, mask)["dR"]),
        h.Axis(hist.axis.Integer(2, 6, name="n_mu", underflow=False, label="Muons in muon-type lepton jets"),
               lambda objs, mask: muons(objs, mask)["n_mu"]),
    ], evt_mask=has_two_lj_muons)


def trigger_sr_displacement_hist():
    """The analysis triggers in the signal without them, against the generated displacement
    (trigger_gen_displacement): the largest L_xy of the dark photons to muons and the largest |d0|
    of their muons, and the dR of the two leading lepton-jet muons. Simulation only."""
    return h.Histogram([
        h.Axis(hist.axis.Integer(0, 2, name="trig_analysis", underflow=False, overflow=False,
                                 label="Analysis triggers"), trigger_flag),
        h.Axis(hist.axis.Variable([0, 0.1, 1, 3, 10, 30, 60, 100, 150, 250, 400, 700], name="gen_lxy",
                                  label=r"Largest generated $L_{xy}$ of the $Z_d \to \mu\mu$ (cm)"),
               lambda objs, mask: trigger_gen_displacement(objs, mask)[0]),
        h.Axis(hist.axis.Variable([0, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 300], name="gen_d0",
                                  label=r"Largest generated $|d_0|$ of their muons (cm)"),
               lambda objs, mask: trigger_gen_displacement(objs, mask)[1]),
        h.Axis(hist.axis.Variable([0, 0.02, 0.05, 0.1, 0.4], name="mumu_dR",
                                  label=r"$\Delta R(\mu, \mu)$ of the two leading muons"),
               lambda objs, mask: trigger_lj_muons(objs, mask)["dR"]),
    ], evt_mask=lambda objs: has_two_lj_muons(objs) & (
        ak.num(decayed_daughter_pairs(objs, slice(None), "genAs_toMu"), axis=1) >= 1))


def trigger_z_probe_hist():
    """The analysis triggers in Z -> mumu events (objects.dsa_probe_muons, alone), one entry per
    tag and probe, against the probe's pT and |eta| and the tag's |eta|, with the reference
    triggers of trigger_axes: the efficiency of both legs of prompt, well-separated muons. The
    pairs of two tags fill both (tag, probe) orders and a probe that is not a tag fills one, so the
    map in |eta| is not symmetric; 14_trigger_corrections.ipynb averages it with its transpose."""
    def probes(objs, mask):
        return derived_objs["dsa_probe_muons"](objs, True)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable([10, 20, 26, 30, 40, 50, 60, 80, 120, 200], name="probe_pt",
                                  label=r"Probe muon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="probe_abseta", label=r"Probe muon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="tag_abseta", label=r"Tag muon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).tag_eta)),
        h.Axis(hist.axis.Variable([71, 81, 101, 111], name="m_tp", label=r"$m$(tag, probe) (GeV)"),
               lambda objs, mask: probes(objs, mask).m_tp),
        h.Axis(hist.axis.Integer(0, 2, name="probe_tight", underflow=False, overflow=False,
                                 label="Probe passes the tight ID"),
               lambda objs, mask: ak.values_astype(probes(objs, mask).tightId, np.int32)),
    ] + trigger_axes(probes))


def trigger_jpsi_probe_hist():
    """The analysis triggers in J/psi -> mumu events (objects.jpsi_probe_dimuons, alone), one entry
    per muon pair, against its pT, dR and |eta| and the pT of its softer muon, with Mu37_TkMu27 as
    the reference (trigger_axes; IsoMu24 is left out, as its isolation fails for two collimated
    muons): the efficiency for two collimated prompt muons, as the two muons of one dark photon"""
    def probes(objs, mask):
        return derived_objs["jpsi_probe_dimuons"](objs, True)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable([20, 40, 50, 60, 80, 100, 150, 300], name="probe_pt",
                                  label=r"Probe dimuon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable(JPSI_DR_EDGES, name="probe_dR", label=r"Probe $\Delta R(\mu, \mu)$"),
               lambda objs, mask: probes(objs, mask).dR),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="probe_abseta", label=r"Probe dimuon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable(JPSI_WINDOW_EDGES, name="m_mumu", label=r"$m(\mu\mu)$ (GeV)"),
               lambda objs, mask: probes(objs, mask).mass),
        h.Axis(hist.axis.Variable([0, 20, 23, 26, 30, 40], name="probe_min_pt",
                                  label=r"Softer probe muon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).min_pt),
    ] + [axis for axis in trigger_axes(probes) if axis.name != "trig_isomu24"])


# The trigger efficiency, version 2 (trigger_efficiency.md), for the signal: its stages (the L1
# seeds of the analysis triggers, the single-muon seeds of the reference Mu37_TkMu27, and the 23 GeV
# paths without the L2-L1 matching) and the dR of its two leading muons in fine bins, reconstructed
# and generated. The seeds are those of the 2018 HLT menu (GRun V83, and the frozen menu of the
# simulation, /frozen/2018/2e34/v3.2/HLT/V1): the four analysis paths are seeded by
# L1_DoubleMu_12_5, L1_DoubleMu_15_5_SQ, L1_DoubleMu_15_7 or L1_TripleMu_5_3_3, and Mu37_TkMu27 by
# L1_SingleMu22 or L1_SingleMu25; they share no seed. The campaigns up to trigger_eff_v3 and
# trigger_eff_egamma_data_v1 used an earlier list without L1_TripleMu_5_3_3 and with
# L1_DoubleMu_15_7_SQ, L1_DoubleMu_15_7_Mass_Min1 and L1_DoubleMu18er2p1, which seed none of these
# paths; in simulation L1_DoubleMu_15_7_Mass_Min1 fires without the four (trigger_efficiency.md).
TRIGGER_L1_DIMU = ("DoubleMu_12_5", "DoubleMu_15_5_SQ", "DoubleMu_15_7", "TripleMu_5_3_3")
TRIGGER_L1_SINGLE = ("SingleMu22", "SingleMu25")
# the variants of the 23 GeV paths without the matching of the L2 muons to the L1 candidates
TRIGGER_NOL2MATCH = ("DoubleL2Mu23NoVtx_2Cha_NoL2Matched", "DoubleL2Mu23NoVtx_2Cha_CosmicSeed_NoL2Matched")
TRIGGER_DR_FINE_EDGES = [round(0.005 * i, 3) for i in range(21)] + [0.15, 0.2, 0.3, 0.4, 1, 3]
TRIGGER_SUB_PT_EDGES = [0, 26, 30, 40, 60, 100, 200]


def bits_present(objs, record_name, names):
    """Whether every named bit exists in objs[record_name]. The 2018 HLT and L1 menus changed between
    runs, so a file of other runs can lack a path or a seed (the paths without the L2-L1 matching
    are missing from part of 2018C)."""
    fields = objs[record_name].fields
    return all(name in fields for name in names)


def any_bit(record_name, names):
    """An event-level function of objs: whether the event fired any of the named bits of
    objs[record_name] (the L1 seeds in "l1", the HLT paths in "hlt"); a bit the file lacks
    (bits_present) counts as not fired"""
    def get(objs):
        record = objs[record_name]
        bits = [record[name] for name in names if name in record.fields]
        if not bits:
            return np.zeros(len(record), dtype=bool)
        return functools.reduce(lambda a, b: a | b, bits)
    return get


def levels_present(objs):
    """Every event of a file whose menus hold all the bits of TRIGGER_LEVELS, none otherwise: the
    stage histograms leave out the runs without them rather than count them as not fired"""
    present = (bits_present(objs, "l1", TRIGGER_L1_DIMU + TRIGGER_L1_SINGLE)
               and bits_present(objs, "hlt", TRIGGER_NOL2MATCH))
    return np.full(len(objs["hlt"]), present)


# (axis name, label, event-level function) of the trigger stages
TRIGGER_LEVELS = (
    ("l1_dimu", "L1 seeds of the analysis triggers", any_bit("l1", TRIGGER_L1_DIMU)),
    ("l1_single", "L1 single-muon seeds (those of Mu37_TkMu27)", any_bit("l1", TRIGGER_L1_SINGLE)),
    ("hlt_nol2match", "Analysis paths without the L2-L1 matching", any_bit("hlt", TRIGGER_NOL2MATCH)),
)


def flag_axes(spec):
    """0/1 axes of event-level flags (spec: tuples of name, label and a function of objs), one
    value per event"""
    def fill(get):
        return lambda objs, mask: ak.values_astype(get(objs)[mask], np.int32)
    return [h.Axis(hist.axis.Integer(0, 2, name=name, underflow=False, overflow=False, label=label),
                   fill(get)) for name, label, get in spec]


def trigger_gen_dR(objs, mask):
    """The dR of the two muons of the leading (highest-pT) generated dark photon that decays to
    muons, per event of mask; -1 without one. Simulation only."""
    dark = decayed_daughter_pairs(objs, mask, "genAs_toMu")
    children = dark.children
    dr = children[:, :, 0].delta_r(children[:, :, 1])
    return ak.fill_none(ak.firsts(dr[ak.argmax(dark.pt, axis=1, keepdims=True)]), -1.0)


def _sr_dr_axis(edges=None, name="mumu_dR", label=r"$\Delta R(\mu, \mu)$ of the two leading muons"):
    """The dR of the two leading lepton-jet muons of the signal, in fine bins below 0.1 by default"""
    return h.Axis(hist.axis.Variable(TRIGGER_DR_FINE_EDGES if edges is None else edges, name=name, label=label),
                  lambda objs, mask: trigger_lj_muons(objs, mask)["dR"])


def _sr_lead_abseta_axis():
    """The |eta| of the leading lepton-jet muon of the signal"""
    return h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="lead_abseta", label=r"Leading muon $|\eta|$"),
                  lambda objs, mask: abs(trigger_lj_muons(objs, mask)["lead"].eta))


def _sr_sub_pt_axis():
    """The pT of the second lepton-jet muon of the signal, coarse"""
    return h.Axis(hist.axis.Variable(TRIGGER_SUB_PT_EDGES, name="sub_pt", label=r"Second muon $p_T$ (GeV)"),
                  lambda objs, mask: trigger_lj_muons(objs, mask)["sub"].pt)


def _sr_trigger_axis():
    """The analysis triggers, 0 or 1 per event"""
    return h.Axis(hist.axis.Integer(0, 2, name="trig_analysis", underflow=False, overflow=False,
                                    label="Analysis triggers"), trigger_flag)


def _sr_gen_mask(objs):
    """Signal events with two lepton-jet muons and a generated dark photon that decays to muons"""
    return has_two_lj_muons(objs) & (ak.num(decayed_daughter_pairs(objs, slice(None), "genAs_toMu"), axis=1) >= 1)


def trigger_sr_dR_fine_hist():
    """The analysis triggers in the signal without them against the dR of the two leading
    lepton-jet muons in steps of 0.005 below 0.1, with the leading muon's |eta| and the second's pT"""
    return h.Histogram([_sr_trigger_axis(), _sr_dr_axis(), _sr_lead_abseta_axis(), _sr_sub_pt_axis()],
                       evt_mask=has_two_lj_muons)


def trigger_sr_gen_dR_hist():
    """The analysis triggers in the signal against the generated dR of the muons of its leading
    dark photon (trigger_gen_dR) and the reconstructed dR of the two leading lepton-jet muons, both
    in fine bins. Simulation only."""
    return h.Histogram([
        _sr_trigger_axis(),
        h.Axis(hist.axis.Variable(TRIGGER_DR_FINE_EDGES, name="gen_dR", label=r"Generated $\Delta R(\mu, \mu)$"),
               trigger_gen_dR),
        _sr_dr_axis(),
    ], evt_mask=_sr_gen_mask)


def _sr_levels_mask(objs):
    """Signal events with two lepton-jet muons, in files whose menus hold all the stage bits"""
    return has_two_lj_muons(objs) & levels_present(objs)


def trigger_sr_levels_hist():
    """The signal by trigger stage (TRIGGER_LEVELS) with the analysis triggers, against the dR of
    its two leading muons and the leading muon's |eta|"""
    return h.Histogram([_sr_trigger_axis()] + flag_axes(TRIGGER_LEVELS) + [_sr_dr_axis(), _sr_lead_abseta_axis()],
                       evt_mask=_sr_levels_mask)


# The EGamma cross-check of the trigger efficiency (trigger_efficiency.md): the efficiency of the
# analysis triggers measured with a reference of electron and photon paths. They are seeded by
# calorimeter seeds and share no muon leg and no L1 seed with the analysis triggers, so their events
# measure the L1 and HLT stages together, free of the correlation of a muon reference. The paths:
# unprescaled in 2018, in the EGamma dataset, with no muon in an HLT leg or the L1 seed; in three
# groups, each a reference of its own.
TRIGGER_EGAMMA_REFERENCE = (
    ("single electron", ("Ele32_WPTight_Gsf", "Ele35_WPTight_Gsf", "Ele115_CaloIdVT_GsfTrkIdT")),
    ("double electron", ("DoubleEle25_CaloIdL_MW", "Ele23_Ele12_CaloIdL_TrackIdL_IsoVL")),
    ("photon", ("Photon200", "DoublePhoton70")),
)
# the values of the l1_seeds axis (trigger_l1_code)
TRIGGER_L1_CODES = ("none", "analysis-trigger seed only", "single-muon seed only", "both", "menu lacks a seed")
# the egamma_dR axis: no EGamma trigger object, within 0.1 of a probe muon, 0.1 to 0.4, beyond
EGAMMA_OBJECT_DR_EDGES = [-1, 0, 0.1, 0.4]
# the first run of each run period of 2018, A to D (the run ranges of the 2018 datasets), for the
# period axis of the EGamma cross-check
RUN_PERIOD_FIRST_RUNS_2018 = (315252, 316998, 319313, 320394)


def run_period_code(objs):
    """Per event, 0 in simulation (run 1) and 1 to 4 in the run periods 2018A to 2018D
    (RUN_PERIOD_FIRST_RUNS_2018), so that the EGamma data of one period, 2018C for the comparison
    with the adopted factors, can be read on their own"""
    run = ak.to_numpy(objs["run_number"])
    return np.searchsorted(RUN_PERIOD_FIRST_RUNS_2018, run, side="right").astype(np.int32)


def egamma_reference_code(objs):
    """Per event, 0 when no path of TRIGGER_EGAMMA_REFERENCE fired, else 1 + the index of the
    first group that did: disjoint categories, so that each group is a reference of its own"""
    code = np.zeros(len(objs["hlt"]), dtype=np.int32)
    for i, (_, paths) in reversed(list(enumerate(TRIGGER_EGAMMA_REFERENCE))):
        code[ak.to_numpy(any_bit("hlt", paths)(objs))] = i + 1
    return code


def trigger_l1_code(objs):
    """Per event, which L1 muon seeds fired (TRIGGER_L1_CODES): 0 none, 1 a seed of the analysis
    triggers only (TRIGGER_L1_DIMU), 2 a single-muon seed only (TRIGGER_L1_SINGLE, those of
    Mu37_TkMu27, which do not seed the analysis triggers), 3 both; 4 in a file whose menu lacks one
    of them (bits_present), so that such runs are not counted as failing"""
    if not bits_present(objs, "l1", TRIGGER_L1_DIMU + TRIGGER_L1_SINGLE):
        return np.full(len(objs["l1"]), 4, dtype=np.int32)
    dimu = ak.to_numpy(any_bit("l1", TRIGGER_L1_DIMU)(objs)).astype(np.int32)
    single = ak.to_numpy(any_bit("l1", TRIGGER_L1_SINGLE)(objs)).astype(np.int32)
    return dimu + 2 * single


def _delta_r(eta1, phi1, eta2, phi2):
    """dR from eta and phi, for records without vector behavior"""
    dphi = (phi1 - phi2 + np.pi) % (2 * np.pi) - np.pi
    return np.hypot(eta1 - eta2, dphi)


def egamma_object_dR(objs, mask, probes, legs):
    """Per probe, how far the EGamma trigger objects lie from its muons: the largest, over the
    electron and photon trigger objects (TrigObj id 11 or 22) above 10 GeV, of the distance to the
    nearer muon of the probe; -1 without such an object. legs(probes) gives the (eta, phi) of each
    muon of a probe. Above 0.4, something other than the probe's muons and their radiation can
    have fired the reference."""
    if "trigObjs" not in objs:
        return ak.full_like(probes.pt, -1.0)
    trig = objs["trigObjs"][mask]
    egamma = trig[((trig.id == 11) | (trig.id == 22)) & (trig.pt > 10)]
    pairs = ak.cartesian({"p": probes, "g": egamma}, nested=True)
    dr = None
    for eta, phi in legs(pairs.p):
        d = _delta_r(eta, phi, pairs.g.eta, pairs.g.phi)
        dr = d if dr is None else np.minimum(dr, d)
    return ak.fill_none(ak.max(dr, axis=-1), -1.0)


def _egamma_axes(probes, legs, period=False):
    """The axes of the EGamma cross-check common to both probe histograms: the probe's environment
    (objects.egamma_environment), the analysis triggers, Mu37_TkMu27, the EGamma reference
    (egamma_reference_code), the L1 muon seeds (trigger_l1_code), and the
    distance of the EGamma trigger objects from the probe's muons (egamma_object_dR); with period,
    also the run period (run_period_code)"""
    def code_axis(name, label, n, get):
        return h.Axis(hist.axis.Integer(0, n, name=name, underflow=False, overflow=False, label=label),
                      lambda objs, mask: ak.values_astype(ak.broadcast_arrays(
                          ak.Array(get(objs))[mask], probes(objs, mask).pt)[0], np.int32))
    extra = [code_axis("period", "Run period (0 simulation, 1 to 4: 2018A to 2018D)", 5,
                       run_period_code)] if period else []
    return extra + [
        h.Axis(hist.axis.Integer(0, 2, name="environment", underflow=False, overflow=False,
                                 label="Probe environment (0 alone, 1 egamma-type lepton jet)"),
               lambda objs, mask: probes(objs, mask).environment),
        code_axis("trig_analysis", "Analysis triggers", 2, evt_cut_defs["pass triggers"]),
        code_axis("trig_tkmu", "HLT_Mu37_TkMu27", 2, lambda objs: objs["hlt"].Mu37_TkMu27),
        code_axis("egamma_ref", "EGamma reference (0 none, 1 single e, 2 double e, 3 photon)", 4,
                  egamma_reference_code),
        code_axis("l1_seeds", "L1 muon seeds (0 none, 1 analysis triggers, 2 single-muon, 3 both)", 5,
                  trigger_l1_code),
        h.Axis(hist.axis.Variable(EGAMMA_OBJECT_DR_EDGES, name="egamma_dR", underflow=False, overflow=True,
                                  label=r"$\Delta R$(EGamma trigger object, nearer probe muon)"),
               lambda objs, mask: egamma_object_dR(objs, mask, probes(objs, mask), legs)),
    ]


def trigger_z_egamma_hist():
    """The analysis triggers in Z -> mumu events for the EGamma cross-check
    (objects.dsa_probe_muons_egamma), one entry per tag and probe, against the probe's pT and
    |eta| and the tag's |eta| (coarser than trigger_z_probes_alone), with _egamma_axes and the run
    period (the J/psi pairs are too few to split by period)"""
    def probes(objs, mask):
        return derived_objs["dsa_probe_muons_egamma"](objs)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable([10, 20, 26, 30, 40, 60, 200], name="probe_pt", underflow=False,
                                  label=r"Probe muon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="probe_abseta", underflow=False,
                                  overflow=False, label=r"Probe muon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="tag_abseta", underflow=False,
                                  overflow=False, label=r"Tag muon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).tag_eta)),
        h.Axis(hist.axis.Variable([71, 81, 101, 111], name="m_tp", underflow=False, overflow=False,
                                  label=r"$m$(tag, probe) (GeV)"),
               lambda objs, mask: probes(objs, mask).m_tp),
    ] + _egamma_axes(probes, lambda p: [(p.eta, p.phi), (p.tag_eta, p.tag_phi)], period=True))


def trigger_jpsi_egamma_hist():
    """The analysis triggers in J/psi -> mumu events for the EGamma cross-check
    (objects.jpsi_probe_dimuons_egamma), one entry per muon pair, against its pT, dR and |eta| and
    whether its softer muon is above 26 GeV (coarser than trigger_jpsi_probes_alone), with
    _egamma_axes"""
    def probes(objs, mask):
        return derived_objs["jpsi_probe_dimuons_egamma"](objs)[mask]
    return h.Histogram([
        h.Axis(hist.axis.Variable([20, 50, 64, 100, 150], name="probe_pt", underflow=False,
                                  label=r"Probe dimuon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).pt),
        h.Axis(hist.axis.Variable([0, 0.03, 0.05, 0.08, 0.12, 0.4], name="probe_dR", underflow=False,
                                  overflow=False, label=r"Probe $\Delta R(\mu, \mu)$"),
               lambda objs, mask: probes(objs, mask).dR),
        h.Axis(hist.axis.Variable(TRIGGER_ABSETA_EDGES, name="probe_abseta", underflow=False,
                                  label=r"Probe dimuon $|\eta|$"),
               lambda objs, mask: abs(probes(objs, mask).eta)),
        h.Axis(hist.axis.Variable(JPSI_WINDOW_EDGES, name="m_mumu", underflow=False, overflow=False,
                                  label=r"$m(\mu\mu)$ (GeV)"),
               lambda objs, mask: probes(objs, mask).mass),
        h.Axis(hist.axis.Variable([0, 26], name="probe_min_pt", underflow=False,
                                  label=r"Softer probe muon $p_T$ (GeV)"),
               lambda objs, mask: probes(objs, mask).min_pt),
    ] + _egamma_axes(probes, lambda p: [(p.mu0.eta, p.mu0.phi), (p.mu1.eta, p.mu1.phi)]))


# helpers for the corrections study (sidm/studies/corrections). The weight
# factors, the working points of the object SFs and the year are added to objs
# by SidmProcessor when it runs with corrections.
@functools.lru_cache(maxsize=None)
def corrections_for(year):
    """Corrections for one year, to evaluate SFs and jet corrections in fill functions"""
    return Corrections(year, names=[])

def lj_constituents(objs, collection, correction=None):
    """Constituents of the lepton jets, one list per event

    With a correction name, the lists are empty in channels that do not apply
    that object correction, so its SF histograms are only filled where it is used.
    """
    constituents = ak.flatten(objs["ljs"][collection], axis=2)
    if correction is not None and correction not in objs["object_corrections"]:
        constituents = constituents[:, :0]
    return constituents

def lj_constituent_sf(objs, collection, correction, which="nominal"):
    """SF of each lepton-jet constituent, at the working point the channel selects"""
    constituents = lj_constituents(objs, collection, correction)
    if correction not in objs["object_corrections"]:
        return constituents.pt
    return corrections_for(objs["year"]).object_sf(
        correction, constituents, objs["object_corrections"][correction], which)

# The scale factors of the lepton-jet constituents (configs/corrections.yaml), each with the
# working point that the lepton-jet source cuts (selections.yaml, ljsource_cuts) select: what the
# analysis applies to the constituents of its selected lepton jets. The probe histograms with
# scale factors (the _sf versions of the control samples) weight each passing probe by them, so
# the passing fraction in simulation is the one with the corrections applied.
LJ_CONSTITUENT_SFS = {"muon_id": "looseID", "dsa_muon_id": "displaced ID",
                      "electron_reco": "always", "photon_pixel_veto": "pixelSeed"}


def sf_categories(names):
    """The categories of the sf axis of a probe histogram with scale factors: "none" (no scale
    factor), "nominal" (each at its nominal value), and <name>Up and <name>Down (one shifted) for
    each correction in names"""
    return ["none", "nominal"] + [f"{name}{shift}" for name in names for shift in ("Up", "Down")]


LJ_SF_CATEGORIES = sf_categories(LJ_CONSTITUENT_SFS)
DSA_SF_CATEGORIES = sf_categories(["dsa_muon_id"])


def combine_sfs(per_correction, ones):
    """{category of sf_categories: factor} from {correction: {"nominal", "up", "down": factor}},
    the factors multiplied over the corrections; ones has the layout of the factors"""
    def product(shifted=None, which="nominal"):
        out = ones
        for name, factors in per_correction.items():
            out = out * factors[which if name == shifted else "nominal"]
        return out
    out = {"none": ones, "nominal": product()}
    for name in per_correction:
        out[f"{name}Up"], out[f"{name}Down"] = product(name, "up"), product(name, "down")
    return out


def lj_sf_factors(ljs, year):
    """{category of LJ_SF_CATEGORIES: factor per lepton jet}, jagged like ljs: the product of the
    scale factors (LJ_CONSTITUENT_SFS) of each lepton jet's constituents"""
    corr = corrections_for(year)
    counts = ak.num(ljs, axis=1)
    flat = ak.flatten(ljs, axis=1)
    per_correction = {}
    for name, working_point in LJ_CONSTITUENT_SFS.items():
        constituents = flat[corr.entry(name)["collection"]]
        per_correction[name] = {
            which: ak.unflatten(np.asarray(ak.prod(
                corr.object_sf(name, constituents, working_point, which), axis=1)), counts)
            for which in ("nominal", "up", "down")}
    return combine_sfs(per_correction, ak.ones_like(ljs.pt))


def nearest_factors(probes, others, factors):
    """{category: factor per probe}: the factors (jagged like others) of the object of others
    within dR < 0.2 of each probe, the one that makes it pass; one for a probe without one"""
    for category, factor in factors.items():
        others = ak.with_field(others, factor, f"sf_{category}")
    closest = probes.nearest(others, threshold=0.2)
    return {category: ak.fill_none(closest[f"sf_{category}"], 1.0) for category in factors}


def lj_composition(probes, ljs):
    """(photons, electrons): the number of each in the lepton jet of ljs within dR < 0.2 of each
    probe, the one that makes it pass, as int32 arrays jagged like probes; -1 for a probe without
    one"""
    ljs = ak.with_field(ljs, ak.num(ljs.photons, axis=2), "n_photons")
    ljs = ak.with_field(ljs, ak.num(ljs.electrons, axis=2), "n_electrons")
    closest = probes.nearest(ljs, threshold=0.2)
    return tuple(ak.values_astype(ak.fill_none(closest[field], -1), np.int32)
                 for field in ("n_photons", "n_electrons"))


def lj_probe_sf(objs, mask, probes, ljs_name):
    """{category of LJ_SF_CATEGORIES: factor per probe}: the scale factors (lj_sf_factors) of the
    selected lepton jet of objs[ljs_name] that makes each probe pass, as the analysis weights its
    selected lepton jets; one for a failing probe"""
    ljs = objs[ljs_name][mask]
    return nearest_factors(probes, ljs, lj_sf_factors(ljs, objs["year"]))


def dsa_sf_factors(dsa, year):
    """{category of DSA_SF_CATEGORIES: scale factor per DSA muon}, jagged like dsa"""
    corr = corrections_for(year)
    working_point = LJ_CONSTITUENT_SFS["dsa_muon_id"]
    return combine_sfs({"dsa_muon_id": {which: corr.object_sf("dsa_muon_id", dsa, working_point,
                                                              which)
                                        for which in ("nominal", "up", "down")}},
                       ak.ones_like(dsa.pt))


def dsa_probe_sf(objs, mask, probes):
    """{category of DSA_SF_CATEGORIES: factor per Z -> mumu probe}: the scale factor of the DSA
    muon of selected_raw_dsa that makes each probe pass; one for a failing probe"""
    dsa = selected_raw_dsa(objs)[mask]
    return nearest_factors(probes, dsa, dsa_sf_factors(dsa, objs["year"]))


def dsa_pair_sf(objs, mask, probes):
    """{category of DSA_SF_CATEGORIES: factor per J/psi -> mumu probe}: the product of the scale
    factors of the distinct DSA muons of selected_raw_dsa matched to its two muons, the ones
    jpsi_dsa_count counts"""
    dsa = selected_raw_dsa(objs)[mask]
    factors = dsa_sf_factors(dsa, objs["year"])
    for category, factor in factors.items():
        dsa = ak.with_field(dsa, factor, f"sf_{category}")
    d0 = probes.mu0.nearest(dsa, threshold=0.2)
    d1 = probes.mu1.nearest(dsa, threshold=0.2)
    has0, has1 = ~ak.is_none(d0, axis=1), ~ak.is_none(d1, axis=1)
    second = has1 & (~has0 | ak.fill_none(d0.idx != d1.idx, True))
    return {c: (ak.where(has0, ak.fill_none(d0[f"sf_{c}"], 1.0), 1.0)
                * ak.where(second, ak.fill_none(d1[f"sf_{c}"], 1.0), 1.0)) for c in factors}

def lj_pfmuon_nearest_muon_dr(objs):
    """dR from each lepton-jet PF muon to the nearest other muon (PF or DSA) of its lepton jet

    9.9 for a muon without a partner.
    """
    ljs = objs["ljs"]
    dr = ljs.pfMuons.metric_table(ljs.muons, axis=2)
    dr = ak.where(dr < 1e-6, 9.9, dr)
    return ak.flatten(ak.fill_none(ak.min(dr, axis=-1), 9.9), axis=2)

def lj_photon_nearest_gen_dr(objs, gens):
    """dR from each lepton-jet photon to the nearest of gens, 9.9 if there is none"""
    photons = lj_constituents(objs, "photons")
    return ak.fill_none(ak.min(photons.metric_table(gens), axis=-1), 9.9)

def egm_energy_variations(objs, collection):
    """The four NanoAOD energy variations of each lepton-jet electron or photon, concatenated"""
    constituents = lj_constituents(objs, collection)
    return ak.concatenate([constituents[v] for v in EGM_ENERGY_VARIATIONS], axis=1)

def egm_energy_variation_index(objs, collection):
    """Index into EGM_ENERGY_VARIATIONS for each entry of egm_energy_variations"""
    pt = lj_constituents(objs, collection).pt
    return ak.concatenate([ak.values_astype(ak.zeros_like(pt), np.int32) + i
                           for i in range(len(EGM_ENERGY_VARIATIONS))], axis=1)

EGM_ENERGY_VARIATIONS = ("dEscaleUp", "dEscaleDown", "dEsigmaUp", "dEsigmaDown")

def lj_with_matched_jet(objs):
    ljs = objs["ljs"]
    return ljs[~ak.is_none(ljs.matched_jet, axis=1)]

def lj_isolation_variant(objs, variant):
    """Lepton-jet isolation with the matched jet energy corrected another way

    The isolation is proportional to the energy of the matched jet, so each
    variant scales it: "raw" undoes the JEC, "jes_up" and "jes_down" shift the
    jet by its total JES uncertainty, and "jer" applies the JER smearing that
    NanoAOD does not. "analysis" is the isolation the selection uses.
    """
    ljs = objs["ljs"]
    if variant == "analysis":
        return ljs.isolation
    jet = ljs.matched_jet
    counts = ak.num(ljs, axis=1)

    def flat(values, fill):
        return np.asarray(ak.flatten(ak.fill_none(values, fill), axis=None))

    has_jet = flat(~ak.is_none(jet, axis=1), False)
    pt, eta = flat(jet.pt, 0.0)[has_jet], flat(jet.eta, 0.0)[has_jet]
    corr = corrections_for(objs["year"])
    factor = np.ones(len(has_jet))
    if variant == "raw":
        factor[has_jet] = 1 - flat(jet.rawFactor, 0.0)[has_jet]
    elif variant in ("jes_up", "jes_down"):
        entry = corr.entry("jet_energy")
        unc = corr.correction(entry["file"], entry["jes_uncertainty"]).evaluate(eta, pt)
        factor[has_jet] = 1 + unc if variant == "jes_up" else 1 - unc
    elif variant == "jer":
        gen = jet.matched_gen
        rho = np.repeat(np.asarray(objs["rho_PFIso"]), counts)
        event = np.repeat(np.asarray(objs["event_number"]), counts)
        factor[has_jet] = corr.jer_smearing_values(
            pt, eta, flat(gen.pt, -1.0)[has_jet], flat(jet.delta_r(gen), np.inf)[has_jet],
            rho[has_jet], event[has_jet])
    else:
        raise ValueError(f"unknown isolation variant {variant!r}")
    return ljs.isolation * ak.unflatten(factor, counts)

def lj_passes_isolation(objs, iso):
    """The SR isolation requirement: below 0.1 for muon-type, 0.2 for egamma-type lepton jets"""
    return iso < ak.where(objs["ljs"].muon_n > 0, 0.1, 0.2)

def lj_isolation_hist(variant):
    return h.Histogram([
        h.Axis(hist.axis.Boolean(name="is_mu", label="muon-type lepton jet"),
               lambda objs, mask: objs["ljs"].muon_n > 0),
        h.Axis(hist.axis.Regular(50, 0, 0.5, name="iso", label=f"lepton-jet isolation ({variant})"),
               lambda objs, mask: lj_isolation_variant(objs, variant)),
    ])

def lj_isolation_flip_hist(variant):
    return h.Histogram([
        h.Axis(hist.axis.Boolean(name="is_mu", label="muon-type lepton jet"),
               lambda objs, mask: objs["ljs"].muon_n > 0),
        h.Axis(hist.axis.Boolean(name="pass_analysis", label="passes the isolation cut"),
               lambda objs, mask: lj_passes_isolation(objs, objs["ljs"].isolation)),
        h.Axis(hist.axis.Boolean(name="pass_variant", label=f"passes it with the {variant} isolation"),
               lambda objs, mask: lj_passes_isolation(objs, lj_isolation_variant(objs, variant))),
    ])

def log_axis(nbins, xmin, xmax, name, label):
    return hist.axis.Regular(nbins, xmin, xmax, transform=hist.axis.transform.log, name=name, label=label)


# Inputs of the ABCD limits (sidm/studies/limit_plotting/shape_tools.py, "the 6D inclusive
# layout"): every variable that splits regions A to D is an axis, so shape_tools slices the
# regions and the m_LJLJ shape out of one histogram per final state. The axes read the
# analysis pair (candidate_ljs, sidm/definitions/README.md), the pair the 2mu2e and 4mu
# event cuts select: LJ0 is its muon-type lepton jet (the leading one in 4mu), LJ1 the other
# one (the egamma-type one in 2mu2e, the subleading one in 4mu). The edges hold the cuts of
# every working point used so far, so that each region is a sum of whole bins.
ABCD_ISO_EDGES = [0, 0.25, 0.3, 0.5]
ABCD_HITS_EDGES = [-0.5, 0.5, 2.5, 3.5]
ABCD_DPHI_EDGES = [0, 2.0, 2.4, 2.6, math.pi]
ABCD_MASS_EDGES = [0, 150, 200, 300, 400, 600, 800, 1000, 1500, 2500]

def abcd_ljs(objs, mask):
    """The analysis pair of the masked events, muon-type first

    The sort is stable, so in 4mu, where both are muon-type, they stay in pT order.
    """
    ljs = objs["candidate_ljs"][mask]
    return ljs[ak.argsort(ljs.muon_n >= 2, ascending=False, stable=True)]

def lj_pixel_hits(lj):
    """Most pixel hits of a muon of the lepton jet, as in the muon-type LJ "displaced" cut"""
    return ak.max(lj.muons.trkNumPixelHits, axis=-1)

def lj_lost_hits(lj):
    """Fewest missing inner hits of an electron or photon of the lepton jet, as in the
    egamma-type LJ "displaced" cut; photons carry 999, which lands in the overflow"""
    return ak.min(lj.egamma.lostHits, axis=-1)

def abcd6d_hist(final_state, iso_scale=1.0):
    """The 6D ABCD histogram of the 2mu2e or 4mu events

    iso_scale multiplies both isolations: 1.10 gives the jet energy uncertainty of the
    signal yield (sidm/studies/systematics, 02_jet_energy.ipynb), since the isolation is
    proportional to the energy of the matched jet.
    """
    disp1, disp1_label = ((lj_lost_hits, "LJ1 missing inner hits") if final_state == "2mu2e"
                          else (lj_pixel_hits, "LJ1 pixel hits"))
    return h.Histogram([
        h.Axis(hist.axis.Variable(ABCD_ISO_EDGES, name="iso0", label="LJ0 isolation"),
               lambda objs, mask: abcd_ljs(objs, mask)[:, 0].isolation * iso_scale),
        h.Axis(hist.axis.Variable(ABCD_ISO_EDGES, name="iso1", label="LJ1 isolation"),
               lambda objs, mask: abcd_ljs(objs, mask)[:, 1].isolation * iso_scale),
        h.Axis(hist.axis.Variable(ABCD_HITS_EDGES, name="disp0", label="LJ0 pixel hits"),
               lambda objs, mask: lj_pixel_hits(abcd_ljs(objs, mask)[:, 0])),
        h.Axis(hist.axis.Variable(ABCD_HITS_EDGES, name="disp1", label=disp1_label),
               lambda objs, mask: disp1(abcd_ljs(objs, mask)[:, 1])),
        h.Axis(hist.axis.Variable(ABCD_DPHI_EDGES, name="abs_dphi", label=r"$|\Delta\phi|$ (LJ0, LJ1)"),
               lambda objs, mask: abs(delta_phi(objs["candidate_ljs"][mask, 1].phi,
                                                objs["candidate_ljs"][mask, 0].phi))),
        h.Axis(hist.axis.Variable(ABCD_MASS_EDGES, name="ljlj_mass", label=r"$m_{LJLJ}$ (GeV)"),
               lambda objs, mask: objs["candidate_ljs"][mask].sum().mass),
    ], evt_mask=evt_cut_defs[final_state])

# muon mass (GeV) used to build the four-vectors of muon-LJ constituents, which mix PF and DSA
# muons and therefore do not carry a consistent mass field
MU_MASS = 0.105658

# binnings shared by the muon-LJ leading-pair companion axes
MULJ_PAIR_LJPT_BINS = [0, 30, 50, 75, 100, 150, 200, 300, 500, 1000]
MULJ_PAIR_MASS_BINS = [0, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2, 3, 4, 5, 6, 8, 12,
                       20, 50, 200]
MULJ_PAIR_ISO_BINS = [0, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 10]
MULJ_PAIR_DXY_BINS = [0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 5, 50, 1000]
MULJ_PAIR_SPREAD_BINS = [0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 1000]
MULJ_PAIR_MUPT_BINS = [0, 10, 15, 20, 23, 26, 30, 40, 60, 100, 200, 1000]
MULJ_PAIR_MJJ_BINS = [0, 80, 130, 150, 200, 250, 300, 380, 500, 600, 780, 1000, 1000000]


# electron mass (GeV), the counterpart of MU_MASS for the electron constituents of egamma-type
# lepton jets, so both LJ types get four-vectors built with a fixed lepton mass hypothesis
E_MASS = 0.000511


def _fixed_mass_p4(obj, mass):
    """Four-vector of obj built with a fixed mass hypothesis."""
    return ak.zip(
        {"pt": obj.pt, "eta": obj.eta, "phi": obj.phi, "mass": ak.full_like(obj.pt, mass)},
        with_name="PtEtaPhiMLorentzVector"
    )


def _dot3(a, b):
    """Scalar product of the spatial parts of a and b."""
    return a.x*b.x + a.y*b.y + a.z*b.z


def _cross3(a, b):
    """Cross product of the spatial parts of a and b, returned as a plain x/y/z record."""
    return ak.zip({"x": a.y*b.z - a.z*b.y,
                   "y": a.z*b.x - a.x*b.z,
                   "z": a.x*b.y - a.y*b.x})


def _unit3(a):
    """a's spatial part rescaled to unit length, as a plain x/y/z record."""
    norm = np.sqrt(_dot3(a, a))
    return ak.zip({"x": a.x/norm, "y": a.y/norm, "z": a.z/norm})


def _cos_angle3(a, b):
    """Cosine of the angle between the spatial parts of a and b."""
    return _dot3(a, b) / np.sqrt(_dot3(a, a)*_dot3(b, b))


def _lj_dilepton_kinematics(objs, mask, kind):
    """Four-vectors of the two leading-pT leptons of every qualifying lepton jet.

    kind "mu"  -- muon-type LJs holding at least two constituent muons (PF and/or DSA), whose
                  four-vectors are built with the PDG muon mass because the merged PF+DSA
                  collection carries no consistent mass field
    kind "egm" -- egamma-type LJs holding at least two constituent electrons

    The reference lepton returned alongside the pair is the one whose direction signs every
    decay angle: the negatively charged constituent when the two leptons carry opposite
    reconstructed charges, otherwise the leading-pT one. |cos(theta*)| does not depend on that
    choice, because the two leptons are back to back in the pair rest frame; the sign does.
    """
    if kind == "mu":
        ljs = objs["mu_ljs"][mask]
        ljs = ljs[ljs.muon_n >= 2]
        leps = ljs.muons
        lep_mass = MU_MASS
    elif kind == "egm":
        ljs = objs["egm_ljs"][mask]
        ljs = ljs[ljs.electron_n >= 2]
        leps = ljs.electrons
        lep_mass = E_MASS
    else:
        raise ValueError(f"unknown lepton-jet kind '{kind}'")

    leps = leps[ak.argsort(leps.pt, axis=-1, ascending=False)]
    lead = leps[:, :, 0]
    sub = leps[:, :, 1]

    lead_p4 = _fixed_mass_p4(lead, lep_mass)
    sub_p4 = _fixed_mass_p4(sub, lep_mass)
    pair = lead_p4 + sub_p4
    pair_p4 = ak.zip(
        {"pt": pair.pt, "eta": pair.eta, "phi": pair.phi, "mass": pair.mass},
        with_name="PtEtaPhiMLorentzVector"
    )

    if "charge" in lead.fields:
        has_charge = (lead.charge*sub.charge) < 0
        take_sub = has_charge & (lead.charge > 0)
    else:
        # no usable charge: fall back to the leading lepton, with the right jagged structure
        has_charge = lead.pt < 0
        take_sub = has_charge
    ref_p4 = ak.zip(
        {"pt": ak.where(take_sub, sub.pt, lead.pt),
         "eta": ak.where(take_sub, sub.eta, lead.eta),
         "phi": ak.where(take_sub, sub.phi, lead.phi),
         "mass": ak.full_like(lead.pt, lep_mass)},
        with_name="PtEtaPhiMLorentzVector"
    )
    return ljs, lead, sub, lead_p4, sub_p4, pair_p4, ref_p4, has_charge


def lj_leading_dilepton_pair(objs, mask, kind):
    """Kinematics of the two leading-pT leptons of each qualifying lepton jet.

    One record is returned per qualifying LJ (see _lj_dilepton_kinematics for what qualifies),
    so every field shares the same (events x LJs) structure and any combination of them can fill
    the axes of one histogram.

    Fields common to both LJ types:
      cosTheta    -- cos(theta*) of the reference lepton in the pair rest frame, measured from
                     the pair's lab flight direction; signed
      absCosTheta -- |cos(theta*)|, which is the same for either lepton of the pair
      ptRatio     -- lab-frame pT(sublead)/pT(lead), in (0, 1]
      mass        -- invariant mass of the pair
      dR          -- dR between the two leptons
      hasCharge   -- 1 when the two leptons carry opposite reconstructed charges, so that
                     cosTheta is signed by the negative lepton, else 0
      iso         -- isolation of the parent LJ
      leadPt/subPt -- lab pT of the two leptons
      ljPt        -- pT of the parent LJ

    Muon-type LJs additionally carry the impact-parameter and DSA fields below. Impact
    parameters are read from the PV-referenced branches (dxyPVSigned, dzPV), which are present
    for both PF and DSA muons. The plain dxy/dz branches must not be used here: they are
    referenced to the first primary vertex for PF muons but to the beamspot for DSA muons, so a
    mixed PF-DSA pair would pick up a spurious offset of order |PV_z| in dz and of order the
    beamspot transverse position in dxy.

      minDxy/maxDxy -- smaller/larger |dxy| of the two muons, w.r.t. the PV [cm]
      dxySpread/dzSpread -- |dxy(lead) - dxy(sub)| / |dz(lead) - dz(sub)| w.r.t. the PV [cm]
      vxySpreadMu/dzSpreadMu -- the parent LJ's vxySpread_mu / dzSpread_mu, i.e. the max over
                     all constituent-muon pairs of the transverse / longitudinal vertex
                     separation, the variables the cosmic spread veto cuts on [cm]
      nDsa        -- number of DSA muons among the two (0 = PF-PF, 1 = PF-DSA, 2 = DSA-DSA)
    """
    ljs, lead, sub, lead_p4, sub_p4, pair_p4, ref_p4, has_charge = \
        _lj_dilepton_kinematics(objs, mask, kind)

    boosted_lead = lead_p4.boost(-pair_p4.boostvec)
    boosted_ref = ref_p4.boost(-pair_p4.boostvec)

    fields = {
        "cosTheta": np.cos(boosted_ref.deltaangle(pair_p4)),
        "absCosTheta": abs(np.cos(boosted_lead.deltaangle(pair_p4))),
        "ptRatio": sub.pt/lead.pt,
        "mass": pair_p4.mass,
        "dR": lead_p4.delta_r(sub_p4),
        "hasCharge": ak.values_astype(has_charge, np.int32),
        "iso": ljs.isolation,
        "leadPt": lead.pt,
        "subPt": sub.pt,
        "ljPt": ljs.pt,
    }

    if kind == "mu":
        # the merged PF+DSA muon collection keeps only the fields common to both, so it carries
        # no type flag; tag DSA muons by matching their pT against the LJ's DSA-only collection
        dsa_pt = ljs.dsaMuons.pt
        n_dsa = (ak.values_astype(ak.any(lead.pt[:, :, None] == dsa_pt, axis=-1), np.int32)
                 + ak.values_astype(ak.any(sub.pt[:, :, None] == dsa_pt, axis=-1), np.int32))
        fields.update({
            "minDxy": np.minimum(abs(lead.dxyPVSigned), abs(sub.dxyPVSigned)),
            "maxDxy": np.maximum(abs(lead.dxyPVSigned), abs(sub.dxyPVSigned)),
            "dxySpread": abs(lead.dxyPVSigned - sub.dxyPVSigned),
            "dzSpread": abs(lead.dzPV - sub.dzPV),
            "nDsa": n_dsa,
            "vxySpreadMu": ljs.vxySpread_mu,
            "dzSpreadMu": ljs.dzSpread_mu,
        })

    return ak.zip(fields)


def mulj_leading_mumu_pair(objs, mask):
    """Kinematics of the two leading-pT muons of each muon-type lepton jet.

    A thin wrapper around lj_leading_dilepton_pair, kept because a number of histograms fill
    from it by name. See that function for the field list.
    """
    return lj_leading_dilepton_pair(objs, mask, "mu")


def mulj_pair_axis(axis, field):
    """Bundle a hist axis with the matching field of mulj_leading_mumu_pair"""
    return h.Axis(axis, lambda objs, mask, field=field: mulj_leading_mumu_pair(objs, mask)[field])


def egmlj_pair_axis(axis, field):
    """Bundle a hist axis with the matching field of the egamma-type LJ electron pair"""
    return h.Axis(axis,
                  lambda objs, mask, field=field:
                  lj_leading_dilepton_pair(objs, mask, "egm")[field])


def mulj_pair_evt_mask(objs):
    """Events holding at least two mu-type LJs with two or more constituent muons.

    These are the events in which a decay angle can be measured for both mu-LJs, i.e. the
    events that fill the mu-LJ event-level pair histograms below.
    """
    ljs = objs["mu_ljs"]
    return ak.num(ljs[ljs.muon_n >= 2], axis=1) >= 2


def mulj_pair_ordered(objs, mask):
    """mulj_leading_mumu_pair records, explicitly pT-ordered by parent LJ within each event.

    The LJ collection is already pT-ordered when it is built and the muon_n >= 2 requirement
    only removes entries, so this sort is a no-op in practice; it is applied anyway so the
    [:, 0] / [:, 1] indexing below does not silently depend on that.
    """
    pairs = mulj_leading_mumu_pair(objs, mask)
    return pairs[ak.argsort(pairs.ljPt, axis=-1, ascending=False)]


def mulj_pair_absCosTheta_axis(axis, idx):
    """Bundle a hist axis with |cos(theta*)| of the idx-th pT-ordered qualifying mu-LJ.

    One value per event, so two such axes can be combined into an event-level 2D histogram.
    Only meaningful under mulj_pair_evt_mask, which guarantees the index exists.
    """
    return h.Axis(axis, lambda objs, mask, idx=idx: mulj_pair_ordered(objs, mask).absCosTheta[:, idx])


def mulj_pair_mjj(objs, mask):
    """The event's muLJ-muLJ invariant mass, broadcast to the per-LJ pair structure.

    The mass is built from the two leading mu-type LJs exactly as the "muLJ-muLJ invariant
    mass" event cuts build it, so the windows of this axis line up with those cuts. Every
    qualifying mu-LJ of an event therefore fills with the same mjj value.
    """
    mjj = objs["mu_ljs"][mask][:, :2].sum().mass
    return ak.broadcast_arrays(mjj, mulj_leading_mumu_pair(objs, mask).absCosTheta)[0]


# ---------------------------------------------------------------------------------------------
# Two-lepton-jet decay-plane observables.
#
# A qualifying LJ is a mu-type LJ with at least two constituent muons or an egamma-type LJ with
# at least two constituent electrons; each contributes the four-vector of its two leading-pT
# leptons ("the pair") and one reference lepton. In an event with at least two qualifying LJs
# the two leading-pT ones, LJ_0 and LJ_1, define
#
#   P_A  = P_0 + P_1                         the parent candidate, mass mjj
#   A frame                                  the rest frame of P_A, in which P_0 and P_1 are
#                                            back to back
#   cosThetaA_i                              the helicity angle: the reference lepton boosted
#                                            from the A frame into its own pair's rest frame,
#                                            measured from that pair's direction in the A frame
#   n_i  = unit(P_i x l_i)                   the normal of each decay plane, in the A frame
#   Phi  = atan2((n_0 x n_1).unit(P_0), n_0.n_1)    signed azimuthal angle between the planes
#   planeAngle = arccos(|n_0.n_1|)           the same angle taken between unoriented planes,
#                                            in [0, pi/2], with cos(2 Phi) = 2 (n_0.n_1)^2 - 1
#
# Phi and planeAngle are invariant under swapping which lepton of a pair defines the plane, so
# the 0-/0+ parent discriminant they carry does not need the lepton charges; only the sign of
# cosThetaA_i and the cos(Phi) (rather than cos(2 Phi)) term do.
# ---------------------------------------------------------------------------------------------

def lj_pair_evt_mask(objs):
    """Events holding at least two qualifying lepton jets of either type."""
    mu_ljs = objs["mu_ljs"]
    egm_ljs = objs["egm_ljs"]
    n_mu = ak.num(mu_ljs[mu_ljs.muon_n >= 2], axis=1)
    n_egm = ak.num(egm_ljs[egm_ljs.electron_n >= 2], axis=1)
    return (n_mu + n_egm) >= 2


def lj_pair_qualifying(objs, mask):
    """Both LJ types' qualifying lepton pairs in one pT-ordered per-event collection."""
    recs = []
    for kind in ("mu", "egm"):
        ljs, _lead, _sub, _lead_p4, _sub_p4, pair_p4, ref_p4, _has_charge = \
            _lj_dilepton_kinematics(objs, mask, kind)
        if kind == "mu":
            # ljs.dsaMuons is the DSA collection the LJ builder kept, i.e. after the "all"
            # dsaMuons object cut, which vetoes DSA tracks segment-matched to a PF muon. Those
            # are exactly the muons PF MET does not already account for.
            dsa = ljs.dsaMuons
            dsa_px = ak.sum(dsa.pt*np.cos(dsa.phi), axis=-1)
            dsa_py = ak.sum(dsa.pt*np.sin(dsa.phi), axis=-1)
        else:
            dsa_px = ak.zeros_like(ljs.pt)
            dsa_py = ak.zeros_like(ljs.pt)
        recs.append(ak.zip({
            "dsaPx": dsa_px,
            "dsaPy": dsa_py,
            "pairPt": pair_p4.pt,
            "pairEta": pair_p4.eta,
            "pairPhi": pair_p4.phi,
            "pairMass": pair_p4.mass,
            "refPt": ref_p4.pt,
            "refEta": ref_p4.eta,
            "refPhi": ref_p4.phi,
            "refMass": ref_p4.mass,
            "ljPt": ljs.pt,
        }))
    both = ak.concatenate(recs, axis=1)
    return both[ak.argsort(both.ljPt, axis=-1, ascending=False)]


def _a_frame_observables(recs):
    """The A-frame angular observables of the two leading entries of recs.

    recs must be a pT-ordered per-event collection carrying the pair and reference-lepton
    four-vector components produced by lj_pair_qualifying (or its gen-level counterpart), with
    at least two entries per event; the caller's event mask is what guarantees that.
    """
    def _p4(rec, prefix):
        return ak.zip({"pt": rec[prefix + "Pt"], "eta": rec[prefix + "Eta"],
                       "phi": rec[prefix + "Phi"], "mass": rec[prefix + "Mass"]},
                      with_name="PtEtaPhiMLorentzVector")

    rec0, rec1 = recs[:, 0], recs[:, 1]
    p0, p1 = _p4(rec0, "pair"), _p4(rec1, "pair")
    l0, l1 = _p4(rec0, "ref"), _p4(rec1, "ref")

    parent = p0 + p1
    parent_p4 = ak.zip(
        {"pt": parent.pt, "eta": parent.eta, "phi": parent.phi, "mass": parent.mass},
        with_name="PtEtaPhiMLorentzVector"
    )
    to_a = -parent_p4.boostvec
    p0a, p1a = p0.boost(to_a), p1.boost(to_a)
    l0a, l1a = l0.boost(to_a), l1.boost(to_a)

    # helicity angles: each reference lepton taken one boost further, into its own pair's rest
    # frame, and measured from that pair's direction in the A frame
    cos_theta_0 = _cos_angle3(l0a.boost(-p0a.boostvec), p0a)
    cos_theta_1 = _cos_angle3(l1a.boost(-p1a.boostvec), p1a)

    # decay-plane normals; the two pairs are back to back in the A frame, so unit(P_0) is the
    # natural axis for the sign of the azimuthal angle between the planes
    n0 = _unit3(_cross3(p0a, l0a))
    n1 = _unit3(_cross3(p1a, l1a))
    n_dot = _dot3(n0, n1)
    phi = np.arctan2(_dot3(_cross3(n0, n1), _unit3(p0a)), n_dot)
    abs_n_dot = abs(n_dot)
    plane_angle = np.arccos(ak.where(abs_n_dot > 1.0, ak.ones_like(abs_n_dot), abs_n_dot))

    return ak.zip({
        "ptAsym": abs(p0.pt - p1.pt)/(p0.pt + p1.pt),
        "ptVecSum": parent_p4.pt,
        "cosThetaA0": cos_theta_0,
        "cosThetaA1": cos_theta_1,
        "absCosThetaA0": abs(cos_theta_0),
        "absCosThetaA1": abs(cos_theta_1),
        "Phi": phi,
        "planeAngle": plane_angle,
    })


def lj_pair_a_frame(objs, mask):
    """Reconstructed A-frame observables of the two leading qualifying lepton jets."""
    return _a_frame_observables(lj_pair_qualifying(objs, mask))


def lj_pair_met_observables(objs, mask):
    """MET of the events that fill the two-LJ decay-plane histograms, raw and DSA-corrected.

    PF MET is built from the particle-flow candidates, which do not include the standalone (DSA)
    muons that the muon-type LJs may be made of, so a signal-like event with DSA muons carries
    fake missing momentum of the size of their pT. metCorr subtracts the DSA constituents of the
    two leading qualifying LJs back out of the MET vector; the DSA set used is the overlap
    removed one the LJ builder keeps, so a DSA track matched to a PF muon is never subtracted
    twice.

    Fields:
      met     -- PF MET pT [GeV]
      metCorr -- |MET vector - sum of the two LJs' DSA-muon pT vectors| [GeV]
    """
    recs = lj_pair_qualifying(objs, mask)
    rec0, rec1 = recs[:, 0], recs[:, 1]
    met = objs["met"][mask]
    met_x = met.pt*np.cos(met.phi)
    met_y = met.pt*np.sin(met.phi)
    corr_x = met_x - (rec0.dsaPx + rec1.dsaPx)
    corr_y = met_y - (rec0.dsaPy + rec1.dsaPy)
    return ak.zip({
        "met": met.pt,
        "metCorr": np.sqrt(corr_x*corr_x + corr_y*corr_y),
    })


def lj_pair_met_axis(axis, field):
    """Bundle a hist axis with one field of lj_pair_met_observables."""
    return h.Axis(axis, lambda objs, mask, f=field: lj_pair_met_observables(objs, mask)[f])


def gen_pair_evt_mask(objs):
    """Signal events whose two dark photons each have a negatively charged daughter lepton."""
    gen_as = objs["genAs"]
    children = gen_as.children
    return ((ak.num(gen_as, axis=1) >= 2)
            & ak.all(ak.num(children[children.pdgId > 0], axis=2) >= 1, axis=1))


def gen_pair_qualifying(objs, mask):
    """The gen-level counterpart of lj_pair_qualifying: the two dark photons and, for each, its
    negatively charged daughter lepton.

    Lepton pdgIds are positive for the negatively charged states (11 = e-, 13 = mu-). A dark
    photon occasionally lists more than one daughter of a given sign, from documentation copies
    in the gen chain; the leading-pT one is taken so exactly one reference lepton is defined per
    dark photon. Daughter masses are set from the pdgId rather than read from the record, whose
    electron mass is not filled consistently.
    """
    gen_as = objs["genAs"][mask]
    gen_as = gen_as[ak.argsort(gen_as.pt, axis=-1, ascending=False)]
    children = gen_as.children
    neg = children[children.pdgId > 0]
    neg = neg[ak.argsort(neg.pt, axis=-1, ascending=False)][:, :, 0]
    is_mu = abs(neg.pdgId) == 13
    lep_mass = ak.where(is_mu, ak.full_like(neg.pt, MU_MASS), ak.full_like(neg.pt, E_MASS))
    return ak.zip({
        "pairPt": gen_as.pt,
        "pairEta": gen_as.eta,
        "pairPhi": gen_as.phi,
        "pairMass": gen_as.mass,
        "refPt": neg.pt,
        "refEta": neg.eta,
        "refPhi": neg.phi,
        "refMass": lep_mass,
        "ljPt": gen_as.pt,
    })


def gen_pair_a_frame(objs, mask):
    """Truth-level A-frame observables, in the rest frame of the two dark photons' sum."""
    return _a_frame_observables(gen_pair_qualifying(objs, mask))


def lj_pair_axis(axis, field, gen=False):
    """Bundle a hist axis with one per-event field of the A-frame observables."""
    source = gen_pair_a_frame if gen else lj_pair_a_frame
    return h.Axis(axis, lambda objs, mask, f=field, s=source: s(objs, mask)[f])


hist_defs = {
    # pv
    "pv_n": obj_attr("pvs", "npvs", nbins=50, label="Number of PVs"),
    "pv_ndof": obj_attr("pvs", "ndof", nbins=25, xmax=100),
    "pv_z": obj_attr("pvs", "z", xmin=-50, xmax=50),
    "pv_rho": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.5, 0.5, name="pv_rho"),
                   lambda objs, mask: objs["pvs"].pos.rho),
        ],
    ),
    # GSFelectron: Plottting electron ID varaiables and plotting 2D hists of the leading electron
    # ID variables in barrel within Delta R < .5 of a dark photon vs the lxy of the dark photon
    "electron_GsfEleDEtaInSeedCut": h.Histogram(
        [
            h.Axis(hist.axis.Regular(35, 0, .0070, name="electron_GsfEleDEtaInSeedCut"),
                   lambda objs, mask: objs["electrons"].GsfEleDEtaInSeedCut_0),
        ],
    ),
    "electron_GsfEleDEtaInSeedCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(35, 0, .0070, name="electron_GsfEleDEtaInSeedCut"),
                   lambda objs, mask: matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleDEtaInSeedCut_0)
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    "electron_GsfEleDPhiInCut": h.Histogram(
        [
            h.Axis(hist.axis.Regular(45, 0, .0450, name="electron_GsfEleDPhiInCut"),
                   lambda objs, mask: objs["electrons"].GsfEleDPhiInCut_0),
        ],
    ),
    "electron_GsfEleDPhiInCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(45, 0, .09, name="electron_GsfEleDPhiInCut"),
                   lambda objs, mask: matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleDPhiInCut_0)
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    "electron_GsfEleEInverseMinusPInverseCut": h.Histogram(
        [
            h.Axis(hist.axis.Regular(60, 0, .3, name="electron_GsfEleEInverseMinusPInverseCut"),
                   lambda objs, mask: objs["electrons"].GsfEleEInverseMinusPInverseCut_0),
        ],
    ),
    "electron_GsfEleEInverseMinusPInverseCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(60, 0, .3, name="electron_GsfEleEInverseMinusPInverseCut"),
                   lambda objs, mask: matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleEInverseMinusPInverseCut_0)
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    "electron_GsfEleRelPFIsoScaledCut": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, .2, name="electron_GsfEleRelPFIsoScaledCut"),
                   lambda objs, mask: (objs["electrons"].GsfEleRelPFIsoScaledCut_0
                                       - .506/objs["electrons"].pt)),
        ],
    ),
    "electron_GsfEleRelPFIsoScaledCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
           # added the alegbra relIso has in the analysis note
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(40, 0, .2, name="electron_GsfEleRelPFIsoScaledCut"),
                   lambda objs, mask: (matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleRelPFIsoScaledCut_0
                                       - .506/(matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].pt))),
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    "electron_GsfEleFull5x5SigmaIEtaIEtaCut": h.Histogram(
        [
            h.Axis(hist.axis.Regular(45, 0, .045, name="electron_GsfEleFull5x5SigmaIEtaIEtaCut"),
                   lambda objs, mask: objs["electrons"].GsfEleFull5x5SigmaIEtaIEtaCut_0),
        ],
    ),
    "electron_GsfEleFull5x5SigmaIEtaIEtaCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(45, 0, .045, name="electron_GsfEleFull5x5SigmaIEtaIEtaCut"),
                   lambda objs, mask: matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleFull5x5SigmaIEtaIEtaCut_0)
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    "electron_GsfEleConversionVetoCut": h.Histogram(
        [
            h.Axis(hist.axis.Regular(2, 0, 2, name="electron_GsfEleConversionVetoCut"),
                   lambda objs, mask: objs["electrons"].GsfEleConversionVetoCut_0),
        ],
    ),
    "electron_GsfEleConversionVetoCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(2, 0, 2, name="electron_GsfEleConversionVetoCut"),
                   lambda objs, mask: matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleConversionVetoCut_0)
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    "electron_GsfEleHadronicOverEMEnergyScaledCut": h.Histogram(
         [
             h.Axis(hist.axis.Regular(30, 0, .15, name="electron_GsfEleHadronicOverEMEnergyScaledCut"),
                    lambda objs, mask: objs["electrons"].GsfEleHadronicOverEMEnergyScaledCut_0),
         ],
     ),
    "electron_GsfEleHadronicOverEMEnergyScaledCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(30, 0, .15, name="electron_GsfEleHadronicOverEMEnergyScaledCut"),
                   lambda objs, mask: matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleHadronicOverEMEnergyScaledCut_0)
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    "electron_GsfEleMissingHitsCut": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="electron_GsfEleMissingHitsCut"),
                   lambda objs, mask: objs["electrons"].GsfEleMissingHitsCut_0),
        ],
    ),
    "electron_GsfEleMissingHitsCut2d": h.Histogram(
        [  # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])[mask]),
            h.Axis(hist.axis.Regular(10, 0, 10, name="electron_GsfEleMissingHitsCut"),
                   lambda objs, mask: matched(objs["electrons"], objs["genAs_toE"], 0.5)[mask, 0:1].GsfEleMissingHitsCut_0)
        ],
        evt_mask = lambda objs: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5)) > 0,
    ),
    # pfelectron
    "electron_n": obj_attr("electrons", "n", nbins=10),
    "electron_pt": obj_attr("electrons", "pt", xmax=500),
    "electron_dxy": obj_attr("electrons", "dxy",),
    "electron_dxy_XXXXLowRange": obj_attr("electrons", "dxy", xmax=0.01),
    "electron_dxy_XXXLowRange": obj_attr("electrons", "dxy", xmax=0.1),
    "electron_dxy_XXLowRange": obj_attr("electrons", "dxy", xmax=0.2),
    "electron_dxy_XLowRange": obj_attr("electrons", "dxy", xmax=1),
    "electron_dxy_lowRange": obj_attr("electrons", "dxy", xmax=5),
    "electron_eta_phi": obj_eta_phi("electrons"),
    "electron_photonIdx": obj_attr("electrons", "photonIdx", xmin=-1, xmax=10, nbins=10),
    "electron_pfRelIso03_all": obj_attr("electrons", "pfRelIso03_all"),
    "electron_pfRelIso03_all_lowRange": obj_attr("electrons", "pfRelIso03_all", xmax=5),
    "electron_r9": obj_attr("electrons", "r9", xmax=40),
    "electron_scEtOverPt": obj_attr("electrons", "scEtOverPt", xmax=10),
    "electron_sieie": obj_attr("electrons", "sieie", xmax=.05),
    "electron_hoe": obj_attr("electrons", "hoe", xmax=1),
    "electron_eInvMinusPInv": obj_attr("electrons", "eInvMinusPInv", xmax=0.5),
    "electron_lostHits": obj_attr("electrons", "lostHits", xmax=10, nbins=10),
    "electron_deltaEtaSC": obj_attr("electrons", "deltaEtaSC", xmin=-0.1, xmax=0.1),
    "electron_nearGenA_n": h.Histogram(
        [
            # number of electrons within dR=0.5 of a genA that decays to electrons
            h.Axis(hist.axis.Integer(0, 10, name="electron_nearGenA_n"),
                   lambda objs, mask: ak.num(matched(objs["electrons"], objs["genAs_toE"], 0.5))),
        ],
    ),
    "electron_nearGenE_n": h.Histogram(
        [
            # number of electrons within dR=0.5 of a genA that decays to electrons
            h.Axis(hist.axis.Integer(0, 10, name="electron_nearGenE_n"),
                   lambda objs, mask: ak.num(matched(objs["electrons"], objs["genEs"], 0.5))),
        ],
    ),
    # pfelectron-genA
    "electron_nearGenA_n_genA_lxy": h.Histogram(
        [
            # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])),
            # electrons within dR=0.5, counted per dark photon (matches the per-genA lxy axis)
            h.Axis(hist.axis.Integer(0, 4, name="electron_nearGenA_n", label="$N_{e}$"),
                   lambda objs, mask: ak.sum(objs["genAs_toE"].metric_table(objs["electrons"]) < 0.5, axis=-1)),
        ],
    ),
    "electron_genA_dR": h.Histogram(
        [
            # dR(e, nearest gen A)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="electron_genA_dR"),
                   lambda objs, mask: dR(objs["electrons"], objs["genAs"]))
        ],
    ),
    # pfelectron-genElectron
    "electron_genE_dR": h.Histogram(
        [
            # dR(e, nearest gen e)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="electron_genE_dR"),
                   lambda objs, mask: dR(objs["electrons"], objs["genEs"]))
        ],
    ),
     "electron_genE_matched_dR": h.Histogram(
        [
            # dR(e, nearest gen e)
            h.Axis(hist.axis.Regular(60, 0, 0.02, name="electron_genE_matched_dR"),
                   lambda objs, mask: dR(objs["electrons"],  objs["electrons"].matched_gen[objs["electrons"].matched_gen.status == 1]))
        ],
    ),
    #jets
    "jet_n": obj_attr("jets", "n"),
    "bjet_n": obj_attr("bjets", "n"),
    # pfphoton
    "photon_n": obj_attr("photons", "n"),
    "photon_pt":obj_attr("photons", "pt", xmax=500),
    "photon_hoe": obj_attr("photons", "hoe", xmax=1),
    "photon_sieie": obj_attr("photons", "sieie", xmax=.05),
    "photon_pfRelIso03_all": obj_attr("photons", "pfRelIso03_all", xmax=5),
    "photon_pfRelIso03_chg": obj_attr("photons", "pfRelIso03_chg", xmax=5),
    "photon_eta_phi": obj_eta_phi("photons"),
    "photon_nearGenA_n": h.Histogram(
        [
            # number of photons within dR=0.5 of a genA that decays to electrons
            h.Axis(hist.axis.Integer(0, 10, name="photon_nearGenA_n"),
                   lambda objs, mask: ak.num(matched(objs["photons"], objs["genAs_toE"], 0.5))),
        ],
    ),
    #electron-photon
    "electron_photon_dR": h.Histogram(
        [
            # dR(e, nearest gen e)
            h.Axis(hist.axis.Regular(50, 0, .3, name="electron_photon_dR"),
                   lambda objs, mask: dR(objs["electrons"], objs["photons"]))
        ],
    ),
    # pfphoton-genA
    "photon_nearGenA_n_genA_lxy": h.Histogram(
        [
            # lxy of dark photon that decays to electrons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toE"])),
            # photons within dR=0.5, counted per dark photon (matches the per-genA lxy axis)
            h.Axis(hist.axis.Integer(0, 4, name="photon_nearGenA_n", label=r"$N_{\gamma}$"),
                   lambda objs, mask: ak.sum(objs["genAs_toE"].metric_table(objs["photons"]) < 0.5, axis=-1)),
        ],
    ),
    "photon_genA_dR": h.Histogram(
        [
            # dR(photon, nearest gen A)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="photon_genA_dR"),
                   lambda objs, mask: dR(objs["photons"], objs["genAs"]))
        ],
    ),
    # pfphoton-genElectron
    "photon_genE_dR": h.Histogram(
        [
            # dR(photon, nearest gen e)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="photon_genE_dR"),
                   lambda objs, mask: dR(objs["photons"], objs["genEs"]))
        ],
    ),
    #met
    "met_pt":obj_attr("met", "pt", xmax=500),
    # pfmuon
    "muon_n": obj_attr("muons", "n"),
    "muon_pt":obj_attr("muons", "pt", xmax=500),
    "muon_dxy":obj_attr("muons", "dxy"),
    "muon_dz":obj_attr("muons", "dz"),
    "muon_dxy_XXXXLowRange": obj_attr("muons", "dxy", xmax=0.01),
    "muon_dxy_XXXLowRange": obj_attr("muons", "dxy", xmax=0.1),
    "muon_dxy_XXLowRange": obj_attr("muons", "dxy", xmax=0.2),
    "muon_dxy_XLowRange": obj_attr("muons", "dxy", xmax=1),
    "muon_dxy_lowRange": obj_attr("muons", "dxy", xmax=5),
    "muon_eta_phi": obj_eta_phi("muons"),
    "muon_absD0": obj_attr("muons", "dxy", absval=True, xmax=500),
    "muon_absD0_lowRange": obj_attr("muons", "dxy", absval=True, xmax=10),
    "muon_nearGenA_n": h.Histogram(
        [
            # number of muons within dR=0.5 of a genA that decays to muons
            h.Axis(hist.axis.Integer(0, 10, name="muon_nearGenA_n"),
                   lambda objs, mask: ak.num(matched(objs["muons"], objs["genAs_toMu"], 0.5))),
        ],
    ),
    "muon_numOverlapSegments_matchedDSAMuons": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10,0, 10, name="muon_numOverlapSegments_matchedDSAMuons"),
                   lambda objs, mask: objs["muons"].matched_dsa_muons[:,:,:1].numMatch),#Also works! idk if the result makes sense, but it runs
        ],
    ),
    "muon_numOverlapSegments_goodMatchedDSAMuons": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10,0, 10, name="muon_numOverlapSegments_matchedDSAMuons"),
                   lambda objs, mask: objs["muons"].good_matched_dsa_muons[:,:,:1].numMatch),#Also works! idk if the result makes sense, but it runs
        ],
    ),



    # pfmuon-genA
    "muon_nearGenA_n_genA_lxy": h.Histogram(
        [
            # lxy of dark photon that decays to muons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toMu"])),
            # PF muons within dR=0.5, counted per dark photon (matches the per-genA lxy axis)
            h.Axis(hist.axis.Integer(0, 4, name="muon_nearGenA_n", label=r"$N_{\mu^{PF}}$"),
                   lambda objs, mask: ak.sum(objs["genAs_toMu"].metric_table(objs["muons"]) < 0.5, axis=-1)),
        ],
    ),
    "muon_genA_dR": h.Histogram(
        [
            # dR(mu, nearest gen A)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="muon_genA_dR"),
                   lambda objs, mask: dR(objs["muons"], objs["genAs"]))
        ],
    ),
    # pfmuon-genMuon
    "muon_genMu_dR": h.Histogram(
        [
            # dR(mu, nearest gen mu)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="muon_genMu_dR"),
                   lambda objs, mask: dR(objs["muons"], objs["genMus"]))
        ],
    ),
    "muon_muon_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(150, 0, 150, name="muon_muon_mass",
                                     label=r"Invariant Mass ($\mu_{0}$, $\mu_{1}$)"),
                   lambda objs, mask: objs["muons"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["muons"]) > 1,
    ),
    "muon_muon_invmass_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 400, name="muon_muon_mass",
                                     label=r"Invariant Mass ($\mu_{0}$, $\mu_{1}$)"),
                   lambda objs, mask: objs["muons"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["muons"]) > 1,
    ),
    "muon_muon_dr": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 6.28, name="muon_muon_dr",
                                     label=r"$\Delta R$($\mu_0$, $\mu_1$)"),
                   lambda objs, mask: objs["muons"][mask, 1].delta_r(
                       objs["muons"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["muons"]) > 1,
    ),
    "muon_genMu_matched_dR": h.Histogram(
        [
            # dR(mu, nearest gen mu)
            h.Axis(hist.axis.Regular(30, 0, 0.01, name="muon_genMu_dR"),
                   lambda objs, mask: dR(objs["muons"], objs["muons"].matched_gen[objs["muons"].matched_gen.status == 1]))
        ],
    ),
    "all_muon_resolution": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -5, 5, name="all_muon_resolution"),
               lambda objs, mask: lepton_dxy_resolution(objs["muons"], objs["pvs"], rank="all"))
        ]
    ),
    "leading_muon_resolution": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -5, 5, name="leading_muon_resolution"),
               lambda objs, mask: lepton_dxy_resolution(objs["muons"], objs["pvs"], rank=0))
        ],
    evt_mask=lambda objs: ak.num(objs["muons"]) > 0,
    ),
    "subleading_muon_resolution": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -5, 5, name="subleading_muon_resolution"),
               lambda objs, mask: lepton_dxy_resolution(objs["muons"], objs["pvs"], rank=1))
        ],
    evt_mask=lambda objs: ak.num(objs["muons"]) > 1,
    ),
    "all_electron_resolution": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -5, 5, name="all_electron_resolution"),
               lambda objs, mask: lepton_dxy_resolution(objs["electrons"], objs["pvs"], rank="all"))
        ]
    ),
     "leading_electron_resolution": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -5, 5, name="leading_electron_resolution"),
               lambda objs, mask: lepton_dxy_resolution(objs["electrons"], objs["pvs"], rank=0))
        ],
     evt_mask=lambda objs: ak.num(objs["electrons"]) > 0,

    ),
     "subleading_electron_resolution": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -5, 5, name="subleading_electron_resolution"),
               lambda objs, mask: lepton_dxy_resolution(objs["electrons"], objs["pvs"], rank=1))
        ],
     evt_mask=lambda objs: ak.num(objs["electrons"]) > 1,

    ),
    "all_muon_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="all_muon_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["muons"], objs["pvs"], rank="all", diff=True))
        ]
    ),
    "leading_muon_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="leading_muon_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["muons"], objs["pvs"], rank=0, diff=True))
        ],
    evt_mask=lambda objs: ak.num(objs["muons"]) > 0,
    ),
    "subleading_muon_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="subleading_muon_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["muons"], objs["pvs"], rank=1, diff=True))
        ],
    evt_mask=lambda objs: ak.num(objs["muons"]) > 1,
    ),
    "all_electron_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="all_electron_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["electrons"], objs["pvs"], rank="all", diff=True))
        ]
    ),
    "leading_electron_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="leading_electron_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["electrons"], objs["pvs"], rank=0, diff=True))
        ],
     evt_mask=lambda objs: ak.num(objs["electrons"]) > 0,
    ),
    "subleading_electron_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="subleading_electron_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["electrons"], objs["pvs"], rank=1, diff=True))
        ],
     evt_mask=lambda objs: ak.num(objs["electrons"]) > 1,
    ),
    "lj_muon_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="lj_muon_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["mu_ljs"].pfMuons, objs["pvs"], rank="all", diff=True))
        ]
    ),
    "lj_leading_muon_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="lj_muon_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["mu_ljs"].pfMuons, objs["pvs"], rank=0, diff=True))
        ],
    evt_mask=lambda objs: ak.num(objs["mu_ljs"].pfMuons) > 0,
    ),
    "lj_subleading_muon_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="lj_subleading_muon_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["mu_ljs"].pfMuons, objs["pvs"], rank=1, diff=True))
        ],
    evt_mask=lambda objs: ak.num(objs["mu_ljs"].pfMuons) > 1,
    ),
    "lj_electron_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="lj_electron_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["egm_ljs"].electrons, objs["pvs"], rank="all", diff=True))
        ]
    ),
    "lj_leading_electron_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="lj_leading_electron_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["egm_ljs"].electrons, objs["pvs"], rank=0, diff=True))
        ],
     evt_mask=lambda objs: ak.num(objs["egm_ljs"].electrons) > 0,
    ),
    "lj_subleading_electron_resolution_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -0.01, 0.01, name="lj_subleading_electron_resolution_diff"),
               lambda objs, mask: lepton_dxy_resolution(objs["egm_ljs"].electrons, objs["pvs"], rank=1, diff=True))
        ],
     evt_mask=lambda objs: ak.num(objs["egm_ljs"].electrons) > 1,
    ),
    # dsamuon
    "dsaMuon_n": obj_attr("dsaMuons", "n"),
    "dsaMuon_pt":obj_attr("dsaMuons", "pt", xmax=500),
    "dsaMuon_dxy":obj_attr("dsaMuons", "dxy"),

    "dsaMuon_eta_phi": obj_eta_phi("dsaMuons"),
    "dsaMuon_absD0": obj_attr("dsaMuons", "dxy", absval=True, xmax=500),
    "dsaMuon_absD0_lowRange": obj_attr("dsaMuons", "dxy", absval=True, xmax=10),
    "dsaMuon_dz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(300, 0, 300, name=r"$DSA $\mu$ dz (cm)"),
                   lambda objs, mask: abs(objs["dsaMuons"].dz)),
        ],
    ),
    "dsaMuon_nearGenA_n": h.Histogram(
        [
            # number of muons within dR=0.5 of a genA that decays to muons
            h.Axis(hist.axis.Integer(0, 10, name="dsaMuon_nearGenA_n"),
                   lambda objs, mask: ak.num(matched(objs["dsaMuons"], objs["genAs_toMu"], 0.5))),
        ],
    ),
    "dsaMuon_numOverlapSegments_matchedMuons": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10,0, 10, name="dsaMuon_numOverlapSegments_matchedMuons"),
                   lambda objs, mask: objs["dsaMuons"].matched_muons[:,:,:1].numMatch),#Also works! idk if the result makes sense, but it runs
        ],
    ),
    "dsaMuon_numOverlapSegments_goodMatchedMuons": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10,0, 10, name="dsaMuon_numOverlapSegments_goodMatchedMuons"),
                   lambda objs, mask: objs["dsaMuons"].good_matched_muons[:,:,:1].numMatch),#Also works! idk if the result makes sense, but it runs
        ],
    ),
    # dsamuon-genA
    "dsaMuon_nearGenA_n_genA_lxy": h.Histogram(
        [
            # lxy of dark photon that decays to dsaMuons
            h.Axis(hist.axis.Regular(100, 0, 500, name="genA_lxy",
                                     label=r"Dark photon $L_{xy}$ [cm]"),
                   lambda objs, mask: lxy(objs["genAs_toMu"])),
            # DSA muons within dR=0.5, counted per dark photon (matches the per-genA lxy axis)
            h.Axis(hist.axis.Integer(0, 4, name="dsaMuon_nearGenA_n", label=r"$N_{\mu^{DSA}}$"),
                   lambda objs, mask: ak.sum(objs["genAs_toMu"].metric_table(objs["dsaMuons"]) < 0.5, axis=-1)),
        ],
    ),
    "dsaMuon_genA_dR": h.Histogram(
        [
            # dR(dsa mu, nearest gen A)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="dsaMuon_genA_dR"),
                   lambda objs, mask: dR(objs["dsaMuons"], objs["genAs"]))
        ],
    ),
    # dsaMuon-genMuon
    "dsaMuon_genMu_dR": h.Histogram(
        [
            # dR(dsa mu, nearest gen mu)
            h.Axis(hist.axis.Regular(50, 0, 2*math.pi, name="dsaMuon_genMu_dR"),
                   lambda objs, mask: dR(objs["dsaMuons"], objs["genMus"]))
        ],
    ),
    #Leading vs subleading muon
    "all_muon0_pt_vs_all_muon1_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name="all_muon0_pt",
                                     label="Leading Event Muon (PF or DSA) pT [GeV]"),
                   lambda objs, mask: ak.sort(
                       ak.concatenate([objs["muons"].pt, objs["dsaMuons"].pt], axis=-1),
                       axis=-1, ascending=False
                   )[mask, 0]),
            h.Axis(hist.axis.Regular(100, 0, 100, name="all_muon1_pt",
                                     label="Sub-leading Event Muon (PF or DSA) pT [GeV]"),
                   lambda objs, mask: ak.sort(
                       ak.concatenate([objs["muons"].pt, objs["dsaMuons"].pt], axis=-1),
                       axis=-1, ascending=False
                   )[mask, 1]),
        ],
        evt_mask=lambda objs: (ak.num(objs["muons"]) + ak.num(objs["dsaMuons"])) > 1,
    ),
    # Muon pT score per lepton jet:
        # 0 = no muons in the jet have pt > 26 GeV
        # 1 = only the leading muon in the jet has pt > 26 GeV
        # 1.5 = both the leading and subleading muon in the jet have pt > 26 GeV
        #
        # Interpretation of sum over two LJs:
        # 3.0: All 4 muons have pt > 26 GeV
        # 2.5: One LJ has two muons with pt > 26 and the other has one
        # 2.0: Scenario B (each dark photon produces a muon with pt > 26)
        # 1.5: Scenario A (a single dark photon contributes both muons)
        # 1.0: Only 1 muon in the event has pt > 26 GeV
        # 0.0: No muons in the event have pt > 26 GeV
    "mu_lj_sum_pt_score": h.Histogram(
        [
            h.Axis(hist.axis.Regular(7, 0, 3.5, name="sum_pt_score",
                                     label="Sum of LJ Muon pT Scores"),
                   lambda objs, mask: (
                       ak.where(ak.sum(objs["candidate_mu_ljs"][mask, 0].muons.pt > 26, axis=-1) >= 2, 1.5,
                                ak.sum(objs["candidate_mu_ljs"][mask, 0].muons.pt > 26, axis=-1))
                       +
                       ak.where(ak.sum(objs["candidate_mu_ljs"][mask, 1].muons.pt > 26, axis=-1) >= 2, 1.5,
                                ak.sum(objs["candidate_mu_ljs"][mask, 1].muons.pt > 26, axis=-1))
                   )),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_mu_ljs"]) >= 2,
    ),


    "dsaMu_dsaMu_dR": h.Histogram(
        [
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(50, 0, 1.0, name="genMu_genMu_dR",
                                     label=r"$\Delta R$(DSA $\mu_0$, DSA $\mu_1$)"),
                   lambda objs, mask: objs["dsaMuons"][mask, 1].delta_r(
                       objs["dsaMuons"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["dsaMuons"]) > 1,
    ),
    "dsaMu_dsaMu_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 1000, name="muon_muon_mass",
                                     label=r"Invariant Mass (DSA $\mu_{0}$, DSA $\mu_{1}$)"),
                   lambda objs, mask: objs["dsaMuons"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["dsaMuons"]) > 1,
    ),


    # lj
    "lj_n": obj_attr("ljs", "n"),
    "lj_iso": obj_attr("ljs", "isolation", nbins=50, xmax=2),
    "egm_lj_n": obj_attr("egm_ljs", "n"),
    "egm_lj_iso": obj_attr("egm_ljs", "isolation", nbins=50, xmax=2),
    "mu_lj_n": obj_attr("mu_ljs", "n"),
    "mu_lj_iso": obj_attr("mu_ljs", "isolation", nbins=50, xmax=2),
    "lj_pt": obj_attr("ljs", "pt", xmax=700),
    "lj_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="lj_e", label="LJ Energy [GeV]"),
                   lambda objs, mask: objs["ljs"][mask].energy),
        ],
    ),
    "lj0_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 400, name="lj0_pt",
                                     label="Leading lepton jet pT [GeV]"),
                   lambda objs, mask: objs["ljs"][mask, 0].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["ljs"]) > 0,
    ),
    "lj1_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 400, name="lj1_pt",
                                     label="Subleading lepton jet pT [GeV]"),
                   lambda objs, mask: objs["ljs"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["ljs"]) > 1,
    ),
    "lj0_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(350, 0, 700, name="lj_e",
                                     label="Leading lepton jet E [GeV]"),
                   lambda objs, mask: objs["ljs"][mask, 0].energy),
        ],
        evt_mask=lambda objs: ak.num(objs["ljs"]) > 0,
    ),
    "lj1_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(350, 0, 700, name="lj_e",
                                     label="Subleading lepton jet E [GeV]"),
                   lambda objs, mask: objs["ljs"][mask, 1].energy),
        ],
        evt_mask=lambda objs: ak.num(objs["ljs"]) > 1,
    ),
    "lj0_dRSpread": h.Histogram(
        [
            h.Axis(hist.axis.Regular(250, 0, 1.0, name="lj0_dRSpread",
                                     label="Leading lepton jet dRSpread"),
                   lambda objs, mask: objs["ljs"][mask, 0].dRSpread),
        ],
        evt_mask=lambda objs: ak.num(objs["ljs"]) > 0,
    ),
    "lj1_dRSpread": h.Histogram(
        [
            h.Axis(hist.axis.Regular(250, 0, 1.0, name="lj1_dRSpread",
                                     label="Subleading lepton jet dRSpread"),
                   lambda objs, mask: objs["ljs"][mask, 1].dRSpread),
        ],
        evt_mask=lambda objs: ak.num(objs["ljs"]) > 1,
    ),
    "lj_eta_phi": obj_eta_phi("ljs"),
    "lj_electronN": obj_attr("ljs", "electron_n", xmax=10, nbins=10),
    "lj_photonN": obj_attr("ljs", "photon_n", xmax=10, nbins=10),
    "lj_muonN": obj_attr("ljs", "muon_n", xmax=10, nbins=10),
    "lj_dsaMuN": obj_attr("ljs", "dsaMu_n", xmax=10, nbins=10),
    "lj_pfMuN": obj_attr("ljs", "pfMu_n", xmax=10, nbins=10),

    "lj_muon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"LJ $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["ljs"].muons.pt),
        ],
    ),
    "lj_pfMuon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"LJ PF $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["ljs"].pfMuons.pt),
        ],
    ),
    "lj_dsaMuon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["ljs"].dsaMuons.pt),
        ],
    ),
    "lj_electron_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"LJ e pT (GeV)"),
                   lambda objs, mask: objs["ljs"].electrons.pt),
        ],
    ),
    "lj_photon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"LJ $\gamma$ pT (GeV)"),
                   lambda objs, mask: objs["ljs"].photons.pt),
        ],
    ),
    "lj_muon_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name=r"LJ $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["ljs"].muons.dxy)),
        ],
    ),
    "lj_pfMuon_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name=r"LJ PF $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["ljs"].pfMuons.dxy)),
        ],
    ),
    "lj_dsaMuon_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name=r"LJ DSA $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["ljs"].dsaMuons.dxy)),
        ],
    ),
    "lj_dsaMuon_dz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 80, name=r"LJ DSA $\mu$ dz (cm)"),
                   lambda objs, mask: abs(objs["ljs"].dsaMuons.dz)),
        ],
    ),
    "lj_electron_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name=r"LJ e dxy (cm)"),
                   lambda objs, mask: abs(objs["ljs"].electrons.dxy)),
        ],
    ),
    "mu_lj_pt": obj_attr("mu_ljs", "pt", xmax=700),
    "pfmu_lj_pt": obj_attr("pfmu_ljs", "pt", xmax=1000),
    "dsamu_lj_pt": obj_attr("dsamu_ljs", "pt", xmax=1000),
    "mu_lj_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="lj_e", label="Mu LJ Energy [GeV]"),
                   lambda objs, mask: objs["mu_ljs"][mask].energy),
        ],
    ),
    "pfmu_lj_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="lj_e", label="PF Mu LJ Energy [GeV]"),
                   lambda objs, mask: objs["pfmu_ljs"][mask].energy),
        ],
    ),
    "dsamu_lj_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="lj_e", label="DSA Mu LJ Energy [GeV]"),
                   lambda objs, mask: objs["dsamu_ljs"][mask].energy),
        ],
    ),
    "mu_lj_muonN": obj_attr("mu_ljs", "muon_n", xmax=10, nbins=10),
    "mu_lj_pfMu_n": obj_attr("mu_ljs", "pfMu_n", xmax=10, nbins=10),
    "mu_lj_dsaMu_n": obj_attr("mu_ljs", "dsaMu_n", xmax=10, nbins=10),
    "egm_lj_pt": obj_attr("egm_ljs", "pt", xmax=700),
    "electron_lj_pt": obj_attr("electron_ljs", "pt", xmax=1000),
    "photon_lj_pt": obj_attr("photon_ljs", "pt", xmax=1000),
    "egm_lj_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="lj_e",
                                     label="EGM LJ Energy [GeV]"),
                   lambda objs, mask: objs["egm_ljs"][mask].energy),
        ],
    ),
    "electron_lj_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="lj_e",
                                     label="Electron LJ Energy [GeV]"),
                   lambda objs, mask: objs["electron_ljs"][mask].energy),
        ],
    ),
    "photon_lj_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="lj_e",
                                     label="Photon LJ Energy [GeV]"),
                   lambda objs, mask: objs["photon_ljs"][mask].energy),
        ],
    ),
    "egm_lj_electronN": obj_attr("egm_ljs", "electron_n", xmax=10, nbins=10),
    "egm_lj_photonN": obj_attr("egm_ljs", "photon_n", xmax=10, nbins=10),
    "egm_lj_electron_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"egm- type LJ e pT (GeV)"),
                   lambda objs, mask: objs["egm_ljs"].electrons.pt),
        ],
    ),
    "egm_lj_photon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"egm- type LJ $\gamma$ pT (GeV)"),
                   lambda objs, mask: objs["egm_ljs"].photons.pt),
        ],
    ),
    "egm_lj_electron_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name=r"egm- type LJ e dxy (cm)"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxy)),
        ],
    ),
    "egm_lj_electron_min_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name=r"egm- type LJ e min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_max_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name=r"egm- type LJ e max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"egm- type LJ e dxy (cm)"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxy)),
        ],
    ),
    "egm_lj_electron_min_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"egm- type LJ e min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_max_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"egm- type LJ e max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .4, name=r"egm- type LJ e dxy (cm)"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxy)),
        ],
    ),
    "egm_lj_electron_min_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .4, name=r"egm- type LJ e min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_max_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .4, name=r"egm- type LJ e max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_dxy_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .2, name=r"egm- type LJ e dxy (cm)"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxy)),
        ],
    ),
    "egm_lj_electron_min_dxy_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .2, name=r"egm- type LJ e min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_max_dxy_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .2, name=r"egm- type LJ e max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_dxy_XXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .1, name=r"egm- type LJ e dxy (cm)"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxy)),
        ],
    ),
    "egm_lj_electron_min_dxy_XXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .1, name=r"egm- type LJ e min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_max_dxy_XXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .1, name=r"egm- type LJ e max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "eLj_electron_min_dxy_XXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .1, name=r"e LJ e min  dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"][(objs["egm_ljs"].electron_n > 0) & (objs["egm_ljs"].photon_n == 0)].electrons.dxy), axis=-1)),
        ],
    ),
    "egLj_electron_min_dxy_XXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, .1, name=r"eg LJ e min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"][(objs["egm_ljs"].electron_n > 0) & (objs["egm_ljs"].photon_n > 0)].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_dxy_XXXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, .01, name=r"egm- type LJ e dxy (cm)"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxy)),
        ],
    ),
    "egm_lj_electron_min_dxy_XXXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, .01, name=r"egm- type LJ e min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_max_dxy_XXXXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, .01, name=r"egm- type LJ e max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"].electrons.dxy), axis=-1)),
        ],
    ),
    "egm_lj_electron_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"egm- type LJ e lostHits"),
                   lambda objs, mask: objs["egm_ljs"].electrons.lostHits),
        ],
    ),
    "egm_lj_electron_min_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"egm- type LJ e min lostHits"),
                   lambda objs, mask: ak.min(objs["egm_ljs"].electrons.lostHits, axis =-1)),
        ],
    ),
    "eLj_electron_min_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"eLJ e min lostHits"),
                   lambda objs, mask: ak.min(objs["egm_ljs"][(objs["egm_ljs"].electron_n > 0) & (objs["egm_ljs"].photon_n == 0)].electrons.lostHits, axis=-1)),
        ]
    ),
    "leading_egm_lj_electron_min_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"Leading egm- type LJ e min lostHits"),
                   lambda objs, mask: ak.min(objs["egm_ljs"][mask, 0].electrons.lostHits, axis=-1)),
        ],
         evt_mask=lambda objs: (ak.num(objs["egm_ljs"]) > 0)
    ),
    "leading_e_lj_electron_min_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"Leading e- type LJ e min lostHits"),
                   lambda objs, mask: ak.min(objs["egm_ljs"][mask, 0].electrons.lostHits, axis=-1)),
        ],
        evt_mask=lambda objs: ( (ak.num(objs["egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["egm_ljs"].electron_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["egm_ljs"].photon_n) == 0, False))),
    ),
    "leading_eg_lj_electron_min_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"Leading eg- type LJ e min lostHits"),
                   lambda objs, mask: ak.max(objs["egm_ljs"][mask, 0].electrons.lostHits, axis=-1)),
        ],
       evt_mask=lambda objs: ( (ak.num(objs["egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["egm_ljs"].electron_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["egm_ljs"].photon_n) > 0, False))),
    ),
    "egm_lj_electron_r9": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 40, name=r"egm- type LJ e r9"),
                   lambda objs, mask: objs["egm_ljs"].electrons.r9),
        ],
    ),
    "egm_lj_electron_scEtOverPt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 10, name=r"egm- type LJ e scEtOverPt"),
                   lambda objs, mask: objs["egm_ljs"].electrons.scEtOverPt),
        ],
    ),
    "eLj_electron_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"eLJ e lostHits"),
                   lambda objs, mask: objs["egm_ljs"][(objs["egm_ljs"].electron_n > 0) & (objs["egm_ljs"].photon_n == 0)].electrons.lostHits),
        ],
    ),
    "egLj_electron_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name=r"eg LJ e lostHits"),
                   lambda objs, mask: objs["egm_ljs"][(objs["egm_ljs"].electron_n > 0) & (objs["egm_ljs"].photon_n > 0)].electrons.lostHits),
        ],
    ),
    "mu_lj_muon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$\mu$- type LJ $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].muons.pt),
        ],
    ),
    "mu_lj_pfMuon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$\mu$- type LJ PF $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.pt),
        ],
    ),
    "mu_lj_dsaMuon_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
        ],
    ),
    "mu_lj_muon_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name=r"$\mu$- type LJ $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].muons.dxy)),
        ],
    ),
    "mu_lj_pfMuon_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 20, name=r"$\mu$- type LJ PF $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].pfMuons.dxy)),
        ],
    ),
    "mu_lj_dsaMuon_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name=r"$\mu$- type LJ DSA $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dxy)),
        ],
    ),
    "mu_lj_dsaMuon_dz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 80, name=r"$\mu$- type LJ DSA $\mu$ dz (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dz)),
        ],
    ),
    "mu_lj_dsaMuon_cosAlpha": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -1, 1, name=r"$\mu$- type LJ DSA $\mu$ cos $\alpha$"),
                  lambda objs, mask: cosAlpha(objs["mu_ljs"].dsaMuons, axis=2)),
        ],
    ),
    "mu_lj_muon_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 10, name=r"$\mu$- type LJ $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].muons.dxy)),
        ],
    ),
    "mu_lj_pfMuon_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 5, name=r"$\mu$- type LJ PF $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].pfMuons.dxy)),
        ],
    ),
    "mu_lj_dsaMuon_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 10, name=r"$\mu$- type LJ DSA $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dxy)),
        ],
    ),
    "mu_lj_muon_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"$\mu$- type LJ $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].muons.dxy)),
        ],
    ),
    "mu_lj_pfMuon_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"$\mu$- type LJ PF $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].pfMuons.dxy)),
        ],
    ),
    "mu_lj_pfMuon_dxy_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name=r"$\mu$- type LJ PF $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].pfMuons.dxy)),
        ],
    ),
    "mu_lj_dsaMuon_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"$\mu$- type LJ DSA $\mu$ dxy (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dxy)),
        ],
    ),
    "mu_lj_muon_min_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name=r"$\mu$- type LJ $mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].muons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_dsaMuon_min_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name=r"$\mu$- type LJ DSA $\mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].dsaMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_pfMuon_min_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 5, name=r"$\mu$- type LJ PF $\mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].pfMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_muon_min_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"$\mu$- type LJ $mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].muons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_dsaMuon_min_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"$\mu$- type LJ DSA $\mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].dsaMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_pfMuon_min_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"$\mu$- type LJ PF $\mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].pfMuons.dxy), axis=-1)),
        ],
    ),
    "pf_mu_lj_pfMuon_min_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"PF $\mu$- type LJ PF $\mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.dxy), axis=-1)),
        ],
    ),
    "pf_mu_lj_pfMuon_max_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"PF $\mu$- type LJ PF $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.dxy), axis=-1)),
        ],
    ),
    "pf_dsa_mu_lj_pfMuon_min_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"PF $\mu$- type LJ PF $\mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_pfMuon_min_dxy_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name=r"$\mu$- type LJ PF $\mu$ min dxy (cm)"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].pfMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_muon_max_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name=r"$\mu$- type LJ $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].muons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_dsaMuon_max_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name=r"$\mu$- type LJ DSA $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].dsaMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_pfMuon_max_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 5, name=r"$\mu$- type LJ PF $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].pfMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_muon_max_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"$\mu$- type LJ $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].muons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_dsaMuon_max_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name=r"$\mu$- type LJ DSA $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].dsaMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_pfMuon_max_dxy_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"$\mu$- type LJ PF $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].pfMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_pfMuon_max_dxy_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name=r"$\mu$- type LJ $\mu$ max dxy (cm)"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].pfMuons.dxy), axis=-1)),
        ],
    ),
    "mu_lj_pfMuon_dxyErr": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"$\mu$- type LJ PF $\mu$ dxy Err"),
                   lambda objs, mask: abs(objs["mu_ljs"].pfMuons.dxyErr)),
        ],
    ),
    "mu_lj_dsaMuon_dxyErr": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"$\mu$- type LJ DSA $\mu$ dxy Err"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dxyPVSignedErr)),
        ],
    ),
    "egm_lj_electron_dxyErr": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"$e\gamma$- type LJ  $e$ dxy Err"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxyErr)),
        ],
    ),
    "mu_lj_pfMuon_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$\mu$- type LJ PF $\mu$ dxy significance"),
                   lambda objs, mask: abs(objs["mu_ljs"].pfMuons.dxy/objs["mu_ljs"].pfMuons.dxyErr)),
        ],
    ),
    "mu_lj_pfMuon_min_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$\mu$- type LJ PF $\mu$ min dxy significance"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].pfMuons.dxy/objs["mu_ljs"].pfMuons.dxyErr), axis =-1)),
        ],
    ),
    "mu_lj_pfMuon_max_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$\mu$- type LJ PF $\mu$ max dxy significance"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].pfMuons.dxy/objs["mu_ljs"].pfMuons.dxyErr), axis =-1)),
        ],
    ),
    "mu_lj_dsaMuon_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$\mu$- type LJ DSA $\mu$ dxy significance"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dxy/objs["mu_ljs"].dsaMuons.dxyPVSignedErr)),
        ],
    ),
    "mu_lj_dsaMuon_min_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$\mu$- type LJ DSA $\mu$ min dxy significance"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"].dsaMuons.dxy/objs["mu_ljs"].dsaMuons.dxyPVSignedErr), axis =-1)),
        ],
    ),
    "mu_lj_dsaMuon_max_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$\mu$- type LJ DSA $\mu$ max dxy significance"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"].dsaMuons.dxy/objs["mu_ljs"].dsaMuons.dxyPVSignedErr), axis =-1)),
        ],
    ),
    "egm_lj_electron_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$e\gamma$- type LJ $e$ dxy significance"),
                   lambda objs, mask: abs(objs["egm_ljs"].electrons.dxy/objs["egm_ljs"].electrons.dxyErr)),
        ],
    ),
    "egm_lj_electron_min_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$e\gamma$- type LJ min $e$ dxy significance"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"].electrons.dxy/objs["egm_ljs"].electrons.dxyErr), axis=-1)),
        ],
    ),
    "egm_lj_electron_max_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name=r"$e\gamma$- type LJ max $e$ dxy significance"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"].electrons.dxy/objs["egm_ljs"].electrons.dxyErr), axis=-1)),
        ],
    ),
    "mu_lj_pfMu_nTrackerLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ nTrackerLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.nTrackerLayers),
        ],
    ),
    "mu_lj_pfMu_min_nTrackerLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ min nTrackerLayers"),
                   lambda objs, mask: ak.min(objs["mu_ljs"].pfMuons.nTrackerLayers, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_max_nTrackerLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ max nTrackerLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].pfMuons.nTrackerLayers, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_nStations": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ nStations"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.nStations),
        ],
    ),

    "mu_lj_pfMu_trkNumPlanes": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ trkNumPlanes"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumPlanes),
        ],
    ),
    "mu_lj_pfMu_trkNumHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ trkNumHits"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumHits),
        ],
    ),
    "mu_lj_pfMu_trkNumDTHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ trkNumDTHHits"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumDTHits),
        ],
    ),
    "mu_lj_pfMu_trkNumCSCHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ PF $\mu$ trkNumCSCits"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumCSCHits),
        ],
    ),
    "mu_lj_pfMu_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ trkNumPixelHits"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumPixelHits),
        ],
    ),
    "mu_lj_pfMu_min_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ min trkNumPixelHits"),
                   lambda objs, mask: ak.min(objs["mu_ljs"].pfMuons.trkNumPixelHits, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].pfMuons.trkNumPixelHits, axis=-1)),
        ],
    ),
    "pf_mu_lj_pfMu_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ trkNumPixelHits"),
                   lambda objs, mask: objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumPixelHits),
        ],
    ),
    "leading_egm_lj_electron_min_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"Leading $e\gamma$- type LJ  $e$ min $d_{xy}$"),
                   lambda objs, mask: ak.max(abs(objs["egm_ljs"][mask, 0].electrons.dxy), axis=-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["egm_ljs"]) > 0)
    ),
    "leading_egm_lj_electron_min_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name=r"Leading $e\gamma$- type LJ  $e$ min $d_{xy}$  significance"),
                   lambda objs, mask: ak.min(abs(objs["egm_ljs"][mask, 0].electrons.dxy/objs["egm_ljs"][mask, 0].electrons.dxyErr), axis =-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["egm_ljs"]) > 0)
    ),
    "leading_mu_lj_pf_muon_min_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name=r"Leading $\mu$- type LJ PF $\mu$ min $d_{xy}$"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][mask, 0].pfMuons.dxy), axis=-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_mu_lj_pf_muon_min_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name=r"Leading $\mu$- type LJ PF $\mu$ min $d_{xy}$  significance"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"][mask, 0].pfMuons.dxy/objs["mu_ljs"][mask, 0].pfMuons.dxyErr), axis =-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_mu_lj_pf_muon_max_dxy_signi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name=r"Leading $\mu$- type LJ PF $\mu$ max $d_{xy}$  significance"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][mask, 0].pfMuons.dxy/objs["mu_ljs"][mask, 0].pfMuons.dxyErr), axis =-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_mu_lj_muon_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"Leading $\mu$- type LJ $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].muons.trkNumPixelHits, axis=-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_mu_lj_dsaMu_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"Leading $\mu$- type LJ dsa $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].dsaMuons.trkNumPixelHits, axis=-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_mu_lj_pfMu_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"Leading $\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].pfMuons.trkNumPixelHits, axis=-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_pf_mu_lj_pfMu_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"Leading PF $\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].pfMuons.trkNumPixelHits, axis=-1)),
        ],
        evt_mask=lambda objs: ((ak.num(objs["mu_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].dsaMu_n) == 0, False))
                              ),
    ),
    "leading_pf_dsa_mu_lj_pfMu_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"leading PF $\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].pfMuons.trkNumPixelHits, axis=-1)),
        ],
        evt_mask=lambda objs: ((ak.num(objs["mu_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].dsaMu_n) > 0, False))
                              ),
    ),
    "leading_mu_lj_muon_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"Leading $\mu$- type LJ $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].muons.trkNumTrkLayers, axis=-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_mu_lj_pfMu_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"Leading $\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].pfMuons.trkNumTrkLayers, axis=-1)),
        ],
        evt_mask=lambda objs: (ak.num(objs["mu_ljs"]) > 0)
    ),
    "leading_pf_mu_lj_pfMu_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"Leading PF $\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].pfMuons.trkNumTrkLayers, axis=-1)),
        ],
        evt_mask=lambda objs: ((ak.num(objs["mu_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].dsaMu_n) == 0, False))
                              ),
    ),
    "leading_pf_dsa_mu_lj_pfMu_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"leading PF $\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][mask, 0].pfMuons.trkNumTrkLayers, axis=-1)),
        ],
        evt_mask=lambda objs: ((ak.num(objs["mu_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["mu_ljs"].dsaMu_n) > 0, False))
                              ),
    ),
    "pf_mu_lj_pfMuon_min_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ min trkNumPixelHits"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumPixelHits), axis=-1)),
        ],
    ),
    "pf_mu_lj_pfMuon_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumPixelHits), axis=-1)),
        ],
    ),
    "pf_dsa_mu_lj_pfMuon_min_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ min trkNumPixelHits"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.trkNumPixelHits), axis=-1)),
        ],
    ),
    "pf_dsa_mu_lj_pfMuon_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.trkNumPixelHits), axis=-1)),
        ],
    ),
    "pf_dsa_mu_lj_pfMu_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ trkNumPixelHits"),
                   lambda objs, mask: objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.trkNumPixelHits),
        ],
    ),
    "mu_lj_muon_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ  $\mu$ trkNumPixelHits"),
                   lambda objs, mask: objs["mu_ljs"].muons.trkNumPixelHits),
        ],
    ),
    "mu_lj_muon_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].muons.trkNumPixelHits, axis=-1)),
        ],
    ),
    "mu_lj_muon_min_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ $\mu$ min trkNumPixelHits"),
                   lambda objs, mask: ak.min(objs["mu_ljs"].muons.trkNumPixelHits, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumTrkLayers),
        ],
    ),
    "mu_lj_muon_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ  $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].muons.trkNumTrkLayers),
        ],
    ),
    "mu_lj_muon_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].muons.trkNumTrkLayers, axis=-1)),
        ],
    ),
    "mu_lj_muon_min_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ min trkNumTrkLayers"),
                   lambda objs, mask: ak.min(objs["mu_ljs"].muons.trkNumTrkLayers, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_min_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ min trkNumTrkLayers"),
                   lambda objs, mask: ak.min(objs["mu_ljs"].pfMuons.trkNumTrkLayers, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].pfMuons.trkNumTrkLayers, axis=-1)),
        ],
    ),
    "pf_mu_lj_pfMu_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumTrkLayers),
        ],
        ),
    "pf_mu_lj_pfMuon_min_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ min trkNumTrkLayers"),
                   lambda objs, mask: ak.min(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumTrkLayers), axis=-1)),
        ],
    ),
    "pf_mu_lj_pfMuon_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumTrkLayers), axis=-1)),
        ],
    ),
    "pf_dsa_mu_lj_pfMu_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.trkNumTrkLayers),
        ],
    ),
    "pf_dsa_mu_lj_pfMu_max_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.trkNumTrkLayers, axis=-1)),
        ],
    ),
    "pf_dsa_mu_lj_pfMu_min_trkNumTrkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ min trkNumTrkLayers"),
                   lambda objs, mask: ak.min(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.trkNumTrkLayers, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkLayers_leading": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF leading $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 0][:,:, 0].trkNumTrkLayers),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkLayers_subleading": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF subleading $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 1][:,:, 1].trkNumTrkLayers),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkPixelHits_leading": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF leading $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 0][:,:, 0].trkNumPixelHits),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkPixelHits_subleading": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF subleading $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 1][:,:, 1].trkNumPixelHits),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkPixelHits_leading_subleading": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF leading $\mu$ trkNumPixelHits"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 1][:,:, 0].trkNumPixelHits),
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF subleading $\mu$ trkNumPixelHits"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 1][:,:, 1].trkNumPixelHits),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkLayers_leading_subleading": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF leading $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 1][:,:, 0].trkNumTrkLayers),
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF  subleading $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons[ak.num(objs["mu_ljs"].pfMuons, axis=2) > 1][:,:, 1].trkNumTrkLayers),
        ],
    ),
    "mu_lj_pfMu_trkNumTrkLayers_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ trkNumTrkLayers"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumTrkLayers),
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ trkNumPixelHits"),
                   lambda objs, mask: objs["mu_ljs"].pfMuons.trkNumPixelHits),
        ],
    ),
    "mu_lj_pfMu_max_trkNumTrkLayers_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].pfMuons.trkNumTrkLayers, axis=-1)),
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].pfMuons.trkNumPixelHits, axis=-1)),
        ],
    ),
    "mu_lj_pfMu_min_trkNumTrkLayers_min_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ min trkNumTrkLayers"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].pfMuons.trkNumTrkLayers, axis=-1)),
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"$\mu$- type LJ PF $\mu$ min trkNumPixelHits"),
                   lambda objs, mask: ak.max(objs["mu_ljs"].pfMuons.trkNumPixelHits, axis=-1)),
        ],
    ),
    "pf_mu_lj_pfMuon_max_trkNumTrkLayers_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumTrkLayers), axis=-1)),
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF $\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n == 0)].pfMuons.trkNumPixelHits), axis=-1)),
        ],
    ),
    "pf_dsa_mu_lj_pfMuon_max_trkNumTrkLayers_max_trkNumPixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ max trkNumTrkLayers"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0) ].pfMuons.trkNumTrkLayers), axis=-1)),
            h.Axis(hist.axis.Regular(20, 0, 20, name=r"PF-DSA $\mu$- type LJ PF $\mu$ max trkNumPixelHits"),
                   lambda objs, mask: ak.max(abs(objs["mu_ljs"][(objs["mu_ljs"].pfMu_n > 0) & (objs["mu_ljs"].dsaMu_n > 0)].pfMuons.trkNumPixelHits), axis=-1)),
        ],
    ),
    "mu_lj_dsaMu_trkNumPlanes": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ DSA $\mu$ trkNumPlanes"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.trkNumPlanes),
        ],
    ),
    "mu_lj_dsaMu_trkNumHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ DSA $\mu$ trkNumHits"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.trkNumHits),
        ],
    ),
    "mu_lj_dsaMu_trkNumDTHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ DSA $\mu$ trkDTHHits"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.trkNumDTHits),
        ],
    ),
    "mu_lj_dsaMu_trkNumCSCHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ DSA $\mu$ trkNumCSCHits"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.trkNumCSCHits),
        ],
    ),
    "mu_lj_dsaMu_nSegments": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ DSA $\mu$ nSegments"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.nSegments),
        ],
    ),
    "mu_lj_dsaMu_nDTSegments": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ DSA $\mu$ nDTSegments"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.nDTSegments),
        ],
    ),
    "mu_lj_dsaMu_nCSCSegments": h.Histogram(
        [
            h.Axis(hist.axis.Regular(40, 0, 40, name=r"$\mu$- type LJ DSA $\mu$ nCSCSegments"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.nCSCSegments),
        ],
    ),
    "mu_lj_muon_eta_phi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -3, 3, name="mu_lj_mu_eta"),
                   lambda objs, mask: objs["mu_ljs"].muons.eta),
            h.Axis(hist.axis.Regular(50, -1*math.pi, math.pi, name="mu_lj_mu_phi"),
                   lambda objs, mask: objs["mu_ljs"].muons.phi),
        ],
    ),
    "egm_lj_electron_eta_phi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -3, 3, name="egm_lj_e_eta"),
                   lambda objs, mask: objs["egm_ljs"].electrons.eta),
            h.Axis(hist.axis.Regular(50, -1*math.pi, math.pi, name="egm_lj_e_phi"),
                   lambda objs, mask: objs["egm_ljs"].electrons.phi),
        ],
    ),
    "lj_electronPhotonN": h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 10, name="lj_electronPhotonN"),
                   lambda objs, mask: objs["ljs"].electron_n + objs["ljs"].photon_n),
        ],
    ),
    # pfelectron-lj
    "electron_lj_dR": h.Histogram(
        [
            # dR(e, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 2*math.pi, name="electron_lj_dR"),
                   lambda objs, mask: dR(objs["electrons"], objs["ljs"]))
        ],
    ),
    "electron_lj_dR_lowRange": h.Histogram(
        [
            # dR(e, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 1.0, name="electron_lj_dR_lowRange"),
                   lambda objs, mask: dR(objs["electrons"], objs["ljs"]))
        ],
    ),
    # pfphoton-lj
    "photon_lj_dR": h.Histogram(
        [
            # dR(e, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 2*math.pi, name="photon_lj_dR"),
                   lambda objs, mask: dR(objs["photons"], objs["ljs"]))
        ],
    ),
    "photon_lj_dR_lowRange": h.Histogram(
        [
            # dR(photon, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 1.0, name="photon_lj_dR_lowRange"),
                   lambda objs, mask: dR(objs["photons"], objs["ljs"]))
        ],
    ),
    "photon_lj_dR_reallyLowRange": h.Histogram(
        [
            # dR(photon, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="photon_lj_dR_reallyLowRange"),
                   lambda objs, mask: dR(objs["photons"], objs["ljs"]))
        ],
    ),
    # pfmuon-lj
    "muon_lj_dR": h.Histogram(
        [
            # dR(mu, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 2*math.pi, name="muon_lj_dR"),
                   lambda objs, mask: dR(objs["muons"], objs["ljs"]))
        ],
    ),
    "muon_lj_dR_lowRange": h.Histogram(
        [
            # dR(mu, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 1.0, name="muon_lj_dR_lowRange"),
                   lambda objs, mask: dR(objs["muons"], objs["ljs"]))
        ],
    ),
    # dsamuon-lj
    "dsaMuon_lj_dR": h.Histogram(
        [
            # dR(dsa mu, nearest LJ)
            h.Axis(hist.axis.Regular(100, 0, 2*math.pi, name="dsaMuon_lj_dR"),
                   lambda objs, mask: dR(objs["dsaMuons"], objs["ljs"]))
        ],
    ),
    "dsaMuon_lj_dR_lowRange": h.Histogram(
        [
            # dR(dsa mu, nearest LJ)
            h.Axis(hist.axis.Regular(50, 0, 1.0, name="dsaMuon_lj_dR_lowRange"),
                   lambda objs, mask: dR(objs["dsaMuons"], objs["ljs"]))
        ],
    ),
    # Analysis pair: leading two eligible LJs surviving generic and
    # typed selection. Inclusive/leading-object diagnostics above still use
    # ljs or the full selected typed views; gen-matched diagnostics stay separate.
    "lj_lj_absdphi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name=r"|$\Delta\phi$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(delta_phi(objs["candidate_ljs"][mask, 1].phi, objs["candidate_ljs"][mask, 0].phi))),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta$R| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 1].delta_r(objs["candidate_ljs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdeta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta\eta$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(objs["candidate_ljs"][mask, 1].eta - objs["candidate_ljs"][mask, 0].eta)),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    # gen-matched pair mass: each dark photon paired with ITS OWN nearest LJ
    # (nearest() maps each genA to its own closest LJ, unlike lj_lj_invmass's
    # blind top-2-by-pT pick), isolating momentum resolution from the small,
    # mass-growing chance of a spurious extra LJ outranking the correct one
    "genA_matched_lj_lj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="genA_matched_ljlj_mass",
                                     label=r"Invariant Mass (gen-matched $LJ_{Z_d,0}$, $LJ_{Z_d,1}$)"),
                   lambda objs, mask: (objs["genAs_toMu"][mask]
                       .nearest(objs["mu_ljs"][mask], threshold=0.4).sum().mass)),
        ],
        evt_mask=lambda objs: (
            (ak.num(objs["genAs_toMu"]) == 2)
            & (ak.num(matched(objs["genAs_toMu"], objs["mu_ljs"], 0.4)) == 2)),
    ),
    "genA_matched_mulj_egmlj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="genA_matched_mulj_egmlj_mass",
                                     label=r"Invariant Mass (gen-matched $\mu$-LJ, $e$-LJ)"),
                   lambda objs, mask: (
                       objs["genAs_toMu"][mask].nearest(objs["mu_ljs"][mask], threshold=0.4).sum()
                       + objs["genAs_toE"][mask].nearest(objs["egm_ljs"][mask], threshold=0.4).sum()
                   ).mass),
        ],
        evt_mask=lambda objs: (
            (ak.num(objs["genAs_toMu"]) == 1) & (ak.num(objs["genAs_toE"]) == 1)
            & (ak.num(matched(objs["genAs_toMu"], objs["mu_ljs"], 0.4)) == 1)
            & (ak.num(matched(objs["genAs_toE"], objs["egm_ljs"], 0.4)) == 1)),
    ),
    "lj_lj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "mulj_egmlj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
        evt_mask=lambda objs: (ak.num(objs["candidate_mu_ljs"]) > 0) & (ak.num(objs["candidate_egm_ljs"]) > 0),
    ),
    "mulj_egmlj_invmass_pixelHits_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <=2), False)
                             & ak.fill_none(ak.firsts(ak.min(objs["candidate_egm_ljs"].electrons.lostHits, axis =-1) >= 1), False)
                             ),
    ),
    "mulj_egmlj_invmass_trkLayers_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <=10), False)
                             & ak.fill_none(ak.firsts(ak.min(objs["candidate_egm_ljs"].electrons.lostHits, axis =-1) >= 1), False)
                             ),
    ),
    "pf_mulj_egmlj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].dsaMu_n) == 0, False))),
    ),
    "1pf_mulj_egmlj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))),
    ),
    "pf_mulj_egmlj_invmass_pixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].dsaMu_n) == 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <=2), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_pixelHits2": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <=2), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_pixelHits1": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <=1), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_pixelHits0": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <=0), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_pixelHits3": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <= 3), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_pixelHits4": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <= 4), False)
                             ),
    ),
    "pf_dsa_mulj_egmlj_invmass_pixelHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].dsaMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumPixelHits, axis =-1) <=2), False)
                             ),
    ),
    "pf_mulj_egmlj_invmass_trkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].dsaMu_n) == 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <=10), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_trkLayers10": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <= 10), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_trkLayers12": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <= 12), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_trkLayers11": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <= 11), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_trkLayers9": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <= 9), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_trkLayers8": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <= 8), False)
                             ),
    ),
    "1pf_mulj_egmlj_invmass_trkLayers7": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <= 7), False)
                             ),
    ),
    "pf_dsa_mulj_egmlj_invmass_trkLayers": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].dsaMu_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.max(objs["candidate_mu_ljs"].pfMuons.trkNumTrkLayers, axis =-1) <=10), False)
                             ),
    ),
    "pf_dsa_mulj_egmlj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].dsaMu_n) > 0, False))),
    ),
    "dsa_mulj_egmlj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].pfMu_n) == 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_mu_ljs"].dsaMu_n) > 0, False))),
    ),
    "mulj_e_lj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].photon_n) == 0, False))),
    ),
    "mulj_1e_lj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))),
    ),
    "mulj_e_lj_invmass_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].photon_n) == 0, False))
                              & ak.fill_none(ak.firsts(ak.min(objs["candidate_egm_ljs"].electrons.lostHits, axis =-1) >= 1), False)),
    ),
    "mulj_1e_lj_invmass_lostHits1": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.min(objs["candidate_egm_ljs"].electrons.lostHits, axis =-1) >= 1), False)),
    ),
    "mulj_1e_lj_invmass_lostHits0": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.min(objs["candidate_egm_ljs"].electrons.lostHits, axis =-1) >= 0), False)),
    ),
    "mulj_1e_lj_invmass_lostHits2": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.min(objs["candidate_egm_ljs"].electrons.lostHits, axis =-1) >= 2), False)),
    ),
    "mulj_eg_lj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].photon_n) > 0, False))),
    ),
    "mulj_eg_lj_invmass_lostHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) > 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].photon_n) > 0, False))
                              & ak.fill_none(ak.firsts(ak.min(objs["candidate_egm_ljs"].electrons.lostHits, axis =-1) >= 1), False)),
    ),
    "mulj_g_lj_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: ((objs["candidate_mu_ljs"][mask, 0] + objs["candidate_egm_ljs"][mask, 0]).mass)),
        ],
       evt_mask=lambda objs: ((ak.num(objs["candidate_mu_ljs"]) > 0)& (ak.num(objs["candidate_egm_ljs"]) > 0)
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].electron_n) == 0, False))
                              & (ak.fill_none(ak.firsts(objs["candidate_egm_ljs"].photon_n) > 0, False))),
    ),
    "lj_lj_invmass_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name="ljlj_mass",
                                     label=r"InvMass($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 1.0, 2.0, name="lj_lj_ptRatio",
                   label="Leading LJ PT / Subleading LJ PT"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 0].pt / objs["candidate_ljs"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    # matchedjet
    "matched_jet_n": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="matched_jet", label="Number of Matched Jet"),
                   lambda objs, mask:  ak.num(ak.drop_none(objs["ljs"].matched_jet.pt))),
        ],
    ),
    "mu_matched_jet_n": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="mu_matched_jet", label="Number of Mu Matched Jet"),
                   lambda objs, mask:  ak.num(ak.drop_none(objs["mu_ljs"].matched_jet.pt))),
        ],
    ),
    "egm_matched_jet_n": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="egm_matched_jet", label="Number of EGM Matched Jet"),
                   lambda objs, mask:  ak.num(ak.drop_none(objs["egm_ljs"].matched_jet.pt))),
        ],
    ),
    "matched_jet_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="matched_jet_pt",
                   label="Matched Jet PT [GeV]"),
                   lambda objs, mask:  objs["ljs"].matched_jet.pt),
        ],
    ),
    "mu_matched_jet_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="mu_matched_jet_pt",
                   label="Mu Matched Jet PT [GeV]"),
                   lambda objs, mask:  objs["mu_ljs"].matched_jet.pt),
        ],
    ),
    "pfmu_matched_jet_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="pfmu_matched_jet_pt",
                   label="PF Mu Matched Jet PT [GeV]"),
                   lambda objs, mask:  objs["pfmu_ljs"].matched_jet.pt),
        ],
    ),
    "dsamu_matched_jet_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="dsamu_matched_jet_pt",
                   label="DSA Mu Matched Jet PT [GeV]"),
                   lambda objs, mask:  objs["dsamu_ljs"].matched_jet.pt),
        ],
    ),
    "egm_matched_jet_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="egm_matched_jet_pt",
                   label="EGM Matched Jet PT [GeV]"),
                   lambda objs, mask:  objs["egm_ljs"].matched_jet.pt),
        ],
    ),
    "electron_matched_jet_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="electron_matched_jet_pt",
                   label="Electron Matched Jet PT [GeV]"),
                   lambda objs, mask:  objs["electron_ljs"].matched_jet.pt),
        ],
    ),
    "photon_matched_jet_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="photon_matched_jet_pt",
                   label="Photon Matched Jet PT [GeV]"),
                   lambda objs, mask:  objs["photon_ljs"].matched_jet.pt),
        ],
    ),
    "matched_jet_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="matched_jet_e", label="Matched Jet Energy [GeV]"),
                   lambda objs, mask:  objs["ljs"].matched_jet.energy),
        ],
    ),
    "mu_matched_jet_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="mu_matched_jet_e", label="Mu Matched Jet Energy [GeV]"),
                   lambda objs, mask:  objs["mu_ljs"].matched_jet.energy),
        ],
    ),
    "pfmu_matched_jet_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="pfmu_matched_jet_e", label="PF Mu Matched Jet Energy [GeV]"),
                   lambda objs, mask:  objs["pfmu_ljs"].matched_jet.energy),
        ],
    ),
    "dsamu_matched_jet_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dsamu_matched_jet_e", label="DSA Mu Matched Jet Energy [GeV]"),
                   lambda objs, mask:  objs["dsamu_ljs"].matched_jet.energy),
        ],
    ),
    "egm_matched_jet_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="egm_matched_jet_e", label="EGM Matched Jet Energy [GeV]"),
                   lambda objs, mask:  objs["egm_ljs"].matched_jet.energy),
        ],
    ),
    "electron_matched_jet_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="electron_matched_jet_e", label="Electron Matched Jet Energy [GeV]"),
                   lambda objs, mask:  objs["electron_ljs"].matched_jet.energy),
        ],
    ),
    "photon_matched_jet_e": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 800, name="photon_matched_jet_e", label="Photon Matched Jet Energy [GeV]"),
                   lambda objs, mask:  objs["photon_ljs"].matched_jet.energy),
        ],
    ),
    "matched_jet_lepfraction": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="matched_jet_lepfraction",
                   label="Matched Jet Lepton Fraction"),
                   lambda objs, mask:  objs["ljs"].lepton_fraction),
        ],
    ),
    "mu_matched_jet_lepfraction": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="mu_matched_jet_lepfraction",
                   label="Mu Matched Jet Lepton Fraction"),
                   lambda objs, mask:  objs["mu_ljs"].lepton_fraction),
        ],
    ),
    "pfmu_matched_jet_lepfraction": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="pfmu_matched_jet_lepfraction",
                   label="PF Mu Matched Jet Lepton Fraction"),
                   lambda objs, mask:  objs["pfmu_ljs"].lepton_fraction),
        ],
    ),
    "dsamu_matched_jet_lepfraction": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="dsamu_matched_jet_lepfraction",
                   label="DSA Mu Matched Jet Lepton Fraction"),
                   lambda objs, mask:  objs["dsamu_ljs"].lepton_fraction),
        ],
    ),
    "egm_matched_jet_lepfraction": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="egm_matched_jet_lepfraction",
                   label="EGM Matched Jet Lepton Fraction"),
                   lambda objs, mask:  objs["egm_ljs"].lepton_fraction),
        ],
    ),
    "electron_matched_jet_lepfraction": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="electron_matched_jet_lepfraction",
                   label="Electron Matched Jet Lepton Fraction"),
                   lambda objs, mask:  objs["electron_ljs"].lepton_fraction),
        ],
    ),
    "photon_matched_jet_lepfraction": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="photon_matched_jet_lepfraction",
                   label="Photon Matched Jet Lepton Fraction"),
                   lambda objs, mask:  objs["photon_ljs"].lepton_fraction),
        ],
    ),
    # matchedjet-lj
    "matched_jet_lj_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.4, name="matched_jet_dR",
                   label="dR(LJ, Matched Jet)"),
                   lambda objs, mask: objs["ljs"].dR_matched_jet),
        ],
    ),
    "mu_matched_jet_lj_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.4, name="mu_matched_jet_lj_dR",
                   label="dR(Mu-LJ, Mu-Matched Jet)"),
                   lambda objs, mask: objs["mu_ljs"].dR_matched_jet),
        ],
    ),
    "pfmu_matched_jet_lj_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.4, name="pfmu_matched_jet_lj_dR",
                   label="dR(PF Mu-LJ, Mu-Matched Jet)"),
                   lambda objs, mask: objs["pfmu_ljs"].dR_matched_jet),
        ],
    ),
    "dsamu_matched_jet_lj_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.4, name="dsamu_matched_jet_lj_dR",
                   label="dR(DSA Mu-LJ, DSA Mu-Matched Jet)"),
                   lambda objs, mask: objs["dsamu_ljs"].dR_matched_jet),
        ],
    ),
    "egm_matched_jet_lj_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.4, name="egm_matched_jet_lj_dR",
                   label="dR(EGM-LJ, EGM-Matched Jet)"),
                   lambda objs, mask: objs["egm_ljs"].dR_matched_jet),
        ],
    ),
    "electron_matched_jet_lj_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.4, name="electron_matched_jet_lj_dR",
                   label="dR(Electron-LJ, Electron EGM-Matched Jet)"),
                   lambda objs, mask: objs["electron_ljs"].dR_matched_jet),
        ],
    ),
    "photon_matched_jet_lj_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.4, name="photon_matched_jet_lj_dR",
                   label="dR(Photon-LJ, Photon EGM-Matched Jet)"),
                   lambda objs, mask: objs["photon_ljs"].dR_matched_jet),
        ],
    ),
    "dpt_matched_jet_lj": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="dpt_matched_jet_lj",
                   label="|Matched Jet $p_{T}$ - LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["ljs"].matched_jet.pt - objs["ljs"].pt)),
        ],
    ),
    "dpt_matched_jet_lj_large": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dpt_matched_jet_lj",
                   label="|Matched Jet $p_{T}$ - LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["ljs"].matched_jet.pt - objs["ljs"].pt)),
        ],
    ),
    "dpt_mu_matched_jet_lj": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="dpt_matched_jet_lj",
                   label="|Mu Matched Jet $p_{T}$ - Mu LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["mu_ljs"].matched_jet.pt - objs["mu_ljs"].pt)),
        ],
    ),
    "dpt_mu_matched_jet_lj_large": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dpt_matched_jet_lj",
                   label="|Mu Matched Jet $p_{T}$ - Mu LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["mu_ljs"].matched_jet.pt - objs["mu_ljs"].pt)),
        ],
    ),
    "dpt_pfmu_matched_jet_lj_large": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dpt_matched_jet_lj",
                   label="|PF Mu Matched Jet $p_{T}$ - PF Mu LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["pfmu_ljs"].matched_jet.pt - objs["pfmu_ljs"].pt)),
        ],
    ),
    "dpt_dsamu_matched_jet_lj_large": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dpt_matched_jet_lj",
                   label="|DSA Mu Matched Jet $p_{T}$ - DSA Mu LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["dsamu_ljs"].matched_jet.pt - objs["dsamu_ljs"].pt)),
        ],
    ),
    "dpt_egm_matched_jet_lj": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="dpt_matched_jet_lj",
                   label="|EGM Matched Jet $p_{T}$ - EGM LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["egm_ljs"].matched_jet.pt - objs["egm_ljs"].pt)),
        ],
    ),
    "dpt_egm_matched_jet_lj_large": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dpt_matched_jet_lj",
                   label="|EGM Matched Jet $p_{T}$ - EGM LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["egm_ljs"].matched_jet.pt - objs["egm_ljs"].pt)),
        ],
    ),
    "dpt_electron_matched_jet_lj_large": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dpt_matched_jet_lj",
                   label="|Electron Matched Jet $p_{T}$ - Electron LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["electron_ljs"].matched_jet.pt - objs["electron_ljs"].pt)),
        ],
    ),
    "dpt_photon_matched_jet_lj_large": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1000, name="dpt_matched_jet_lj",
                   label="|Photon Matched Jet $p_{T}$ - Photon LJ $p_{T}$|"),
                   lambda objs, mask: abs(objs["photon_ljs"].matched_jet.pt - objs["photon_ljs"].pt)),
        ],
    ),
    "mj_lj_Eratio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="mj_lj_Eratio",
                   label=r"$E_{Matched Jet} / E_{LJ}$"),
                   lambda objs, mask:  (objs["ljs"].matched_jet.energy / objs["ljs"].energy)),
        ],
    ),
    "mu_mj_lj_Eratio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="mu_mj_lj_Eratio",
                   label=r"Mu-type $E_{Matched Jet} / E_{LJ}$"),
                   lambda objs, mask:  (objs["mu_ljs"].matched_jet.energy / objs["mu_ljs"].energy)),
        ],
    ),
    "pfmu_mj_lj_Eratio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="pfmu_mj_lj_Eratio",
                   label=r"PF Mu-type $E_{Matched Jet} / E_{LJ}$"),
                   lambda objs, mask:  (objs["pfmu_ljs"].matched_jet.energy / objs["pfmu_ljs"].energy)),
        ],
    ),
    "dsamu_mj_lj_Eratio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="dsamu_mj_lj_Eratio",
                   label=r"DSA Mu-type $E_{Matched Jet} / E_{LJ}$"),
                   lambda objs, mask:  (objs["dsamu_ljs"].matched_jet.energy / objs["dsamu_ljs"].energy)),
        ],
    ),
    "egm_mj_lj_Eratio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="egm_mj_lj_Eratio",
                   label=r"EGM-type $E_{Matched Jet} / E_{LJ}$"),
                   lambda objs, mask:  (objs["egm_ljs"].matched_jet.energy / objs["egm_ljs"].energy)),
        ],
    ),
    "electron_mj_lj_Eratio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="electron_mj_lj_Eratio",
                   label=r"Electron-type $E_{Matched Jet} / E_{LJ}$"),
                   lambda objs, mask:  (objs["electron_ljs"].matched_jet.energy / objs["electron_ljs"].energy)),
        ],
    ),
    "photon_mj_lj_Eratio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="photon_mj_lj_Eratio",
                   label=r"Photon-type $E_{Matched Jet} / E_{LJ}$"),
                   lambda objs, mask:  (objs["photon_ljs"].matched_jet.energy / objs["photon_ljs"].energy)),
        ],
    ),
    # lj isolation
    "lj_isolation": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 2, name="lj_isolation",
                   label="LJ Isolation"),
                   lambda objs, mask:  objs["ljs"].isolation),
        ],
    ),
    "lj_isolation_zoom": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.2, name="lj_isolation",
                   label="LJ Isolation"),
                   lambda objs, mask:  objs["ljs"].isolation),
        ],
    ),
    "mu_lj_isolation_zoom": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.2, name="mu_lj_isolation",
                   label="Mu-LJ Isolation"),
                   lambda objs, mask:  objs["mu_ljs"].isolation),
        ],
    ),
    "pfmu_lj_iso": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 2, name="pfmu_lj_isolation",
                   label="PF Mu-LJ Isolation"),
                   lambda objs, mask:  objs["pfmu_ljs"].isolation),
        ],
    ),
    "pfmu_lj_isolation_zoom": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.2, name="pfmu_lj_isolation",
                   label="PF Mu-LJ Isolation"),
                   lambda objs, mask:  objs["pfmu_ljs"].isolation),
        ],
    ),
    "dsamu_lj_iso": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 2, name="dsamu_lj_isolation",
                   label="DSA Mu-LJ Isolation"),
                   lambda objs, mask:  objs["dsamu_ljs"].isolation),
        ],
    ),
    "dsamu_lj_isolation_zoom": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.2, name="dsamu_lj_isolation",
                   label="DSA Mu-LJ Isolation"),
                   lambda objs, mask:  objs["dsamu_ljs"].isolation),
        ],
    ),
    "egm_lj_isolation_zoom": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.2, name="egm_lj_isolation",
                   label="EGM-LJ Isolation"),
                   lambda objs, mask:  objs["egm_ljs"].isolation),
        ],
    ),
    "electron_lj_iso": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 2, name="electron_lj_isolation",
                   label="Electron-LJ Isolation"),
                   lambda objs, mask:  objs["electron_ljs"].isolation),
        ],
    ),
    "electron_lj_isolation_zoom": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.2, name="electron_lj_isolation",
                   label="Electron-LJ Isolation"),
                   lambda objs, mask:  objs["electron_ljs"].isolation),
        ],
    ),
    "photon_lj_iso": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 2, name="photon_lj_isolation",
                   label="Photon-LJ Isolation"),
                   lambda objs, mask:  objs["photon_ljs"].isolation),
        ],
    ),
    "photon_lj_isolation_zoom": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 0.2, name="photon_lj_isolation",
                   label="Photon-LJ Isolation"),
                   lambda objs, mask:  objs["photon_ljs"].isolation),
        ],
    ),
    # ABCD pair observables use the same candidate pair as channel/event cuts.
    "lj_lj_absdphi_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name=r"|$\Delta\phi$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(delta_phi(objs["candidate_ljs"][mask, 1].phi, objs["candidate_ljs"][mask, 0].phi))),
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdphi_absdR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name=r"|$\Delta\phi$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(delta_phi(objs["candidate_ljs"][mask, 1].phi, objs["candidate_ljs"][mask, 0].phi))),
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta$R| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 1].delta_r(objs["candidate_ljs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdphi_absdeta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name=r"|$\Delta\phi$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(delta_phi(objs["candidate_ljs"][mask, 1].phi, objs["candidate_ljs"][mask, 0].phi))),
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta\eta$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(objs["candidate_ljs"][mask, 1].eta - objs["candidate_ljs"][mask, 0].eta)),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdphi_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name=r"|$\Delta\phi$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(delta_phi(objs["candidate_ljs"][mask, 1].phi, objs["candidate_ljs"][mask, 0].phi))),
            h.Axis(hist.axis.Regular(100, 1.0, 2.0, name="lj_lj_ptRatio",
                                     label="Leading LJ PT / Subleading LJ PT"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 0].pt / objs["candidate_ljs"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdR_absdeta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta$R| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 1].delta_r(objs["candidate_ljs"][mask, 0])),
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta\eta$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(objs["candidate_ljs"][mask, 1].eta - objs["candidate_ljs"][mask, 0].eta)),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdR_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta$R| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 1].delta_r(objs["candidate_ljs"][mask, 0])),
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdR_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta$R| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 1].delta_r(objs["candidate_ljs"][mask, 0])),
            h.Axis(hist.axis.Regular(100, 1.0, 2.0, name="lj_lj_ptRatio",
                   label="Leading LJ PT / Subleading LJ PT"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 0].pt / objs["candidate_ljs"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdeta_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta\eta$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(objs["candidate_ljs"][mask, 1].eta - objs["candidate_ljs"][mask, 0].eta)),
            h.Axis(hist.axis.Regular(100, 0, 1200, name="ljlj_mass",
                                     label=r"Invariant Mass ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: objs["candidate_ljs"][mask, :2].sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    "lj_lj_absdeta_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name=r"|$\Delta\eta$| ($LJ_{0}$, $LJ_{1}$)"),
                   lambda objs, mask: abs(objs["candidate_ljs"][mask, 1].eta - objs["candidate_ljs"][mask, 0].eta)),
            h.Axis(hist.axis.Regular(100, 1.0, 2.0, name="lj_lj_ptRatio",
                   label="Leading LJ PT / Subleading LJ PT"),
                   lambda objs, mask: objs["candidate_ljs"][mask, 0].pt / objs["candidate_ljs"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["candidate_ljs"]) > 1,
    ),
    # gen
    "gen_abspid": h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 40, name="gen_abspid"),
                   lambda objs, mask: abs(objs["gens"].pdgId)),
        ],
    ),
    # genelectron
    "genE_n": obj_attr("genEs", "n"),
    "genE_pt": obj_attr("genEs", "pt"),
    "genE_pt_highRange": obj_attr("genEs", "pt", xmax=700),
    "genE_dxy": obj_attr("genEs", "dxy", absval=True, xmax=10, nbins=100),
    "genE_dxy_lowRange": obj_attr("genEs", "dxy", absval=True, xmax=1, nbins=100),
    "genE_dxy_XLowRange": obj_attr("genEs", "dxy", absval=True, xmax=0.1, nbins=100),
    "genE_dxy_XXLowRange": obj_attr("genEs", "dxy", absval=True, xmax=0.01, nbins=100),
    "genE_matched_electron_pt":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name="genE_matched_electron_pt",
                                     label="genE_matched_electron_pt"),
                   lambda objs, mask: objs["electrons"].matched_gen[objs["electrons"].matched_gen.status == 1].pt),
        ],
    ),
    "genE_matched_electron_dxy":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genE_matched_electron_dxy",
                                     label="genE_matched_electron_dxy"),
                   lambda objs, mask: abs(dxy(objs["electrons"].matched_gen[objs["electrons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genE_matched_electron_dxy_lowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.05, name="genE_matched_electron_dxy",
                                     label="genE_matched_electron_dxy"),
                   lambda objs, mask: abs(dxy(objs["electrons"].matched_gen[objs["electrons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genE_matched_electron_dxy_XLowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genE_matched_electron_dxy",
                                     label="genE_matched_electron_dxy"),
                   lambda objs, mask: abs(dxy(objs["electrons"].matched_gen[objs["electrons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genE_matched_lj_electron_dxy":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genE_matched_lj_electron_dxy",
                                     label="genE_matched_lj_electron_dxy"),
                   lambda objs, mask: abs(dxy(objs["egm_ljs"].electrons.matched_gen[objs["egm_ljs"].electrons.matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genE_matched_lj_electron_dxy_lowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.05, name="genE_matched_lj_electron_dxy",
                                     label="genE_matched_lj_electron_dxy"),
                   lambda objs, mask: abs(dxy(objs["electrons"].matched_gen[objs["electrons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genE_matched_lj_electron_dxy_XLowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genE_matched_electron_dxy",
                                     label="genE_matched_electron_dxy"),
                   lambda objs, mask: abs(dxy(objs["electrons"].matched_gen[objs["electrons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genE_matched_electron_status":  h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 50, name="genE_matched_electron_status",
                                     label="genE_matched_electron_status"),
                   lambda objs, mask: objs["electrons"].matched_gen.status),
        ],
    ),
    "genE0_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="genE0_pt",
                                     label=r"Leading gen-level electron $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genEs"][mask, 0].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 0,
    ),
    "genE0_pt_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(70, 0, 700, name="genE_pt",
                                     label=r"Leading gen-level electron $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genEs"][mask, 0].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 0,
    ),
    "genE0_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genE0_dxy",
                                     label=r"Leading gen-level electron $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genEs"][mask, 0], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 0,
    ),
    "genE0_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genE0_dxy",
                                     label=r"Leading gen-level electron $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genEs"][mask, 0], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 0,
    ),
    "genE1_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="genE1_pt",
                                     label=r"Sub-leading gen-level electron $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genEs"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE1_pt_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(70, 0, 700, name="genE_pt",
                                     label=r"Sub-leading gen-level electron $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genEs"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE1_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genE1_dxy",
                                     label=r"Sub-leading gen-level electron $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genEs"][mask, 1], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE1_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genE1_dxy",
                                     label=r"Sub-leading gen-level electron $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genEs"][mask, 1], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_eta_phi": obj_eta_phi("genEs"),
    "genE_parent_absPdgId": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 50, name="genE_parent_absPdgId"),
                   lambda objs, mask: abs(objs["genEs"].parent.pdgId)),
        ],
    ),
    # genelectron-genelectron
    "genE_genE_dR": h.Histogram(
        [
            # dR(subleading gen E, leading gen E)
            h.Axis(hist.axis.Regular(100, 0, 1.0, name="genE_genE_dR",
                                     label=r"$\Delta R$($e_0^{gen}$, $e_1^{gen}$)"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_genE_dR_lowRange": h.Histogram(
        [
            # dR(subleading gen E, leading gen E)
            h.Axis(hist.axis.Regular(75, 0, 0.5, name="genE_genE_dR_lowRange",
                                     label=r"$\Delta R$($e_0^{gen}$, $e_1^{gen}$)"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_genE_dR_XLowRange": h.Histogram(
        [
            # dR(subleading gen E, leading gen E)
            h.Axis(hist.axis.Regular(50, 0, 0.1, name="genE_genE_dR_lowRange",
                                     label=r"$\Delta R$($e_0^{gen}$, $e_1^{gen}$)"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_genE_dR_XXLowRange": h.Histogram(
        [
            # dR(subleading gen E, leading gen E)
            h.Axis(hist.axis.Regular(50, 0, 0.04, name="genE_genE_dR_lowRange",
                                     label=r"$\Delta R$($e_0^{gen}$, $e_1^{gen}$)"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_genE_dEta": h.Histogram(
        [
            # abs(dEta(subleading gen E, leading gen E))
            h.Axis(hist.axis.Regular(50, 0, 1.0, name="genE_genE_dEta",
                                     label=r"$\Delta\, \eta$($e_0^{gen}$, $e_1^{gen}$)"),
                   lambda objs, mask: abs(objs["genEs"][mask, 1].eta
                                          - objs["genEs"][mask, 0].eta)),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_genE_dPhi": h.Histogram(
        [
            # Wrapped |Delta phi|; retain the 0..1 rad zoom range.
            h.Axis(hist.axis.Regular(50, 0, 1.0, name="genE_genE_dPhi",
                                     label=r"$|\Delta\phi|$($e_0^{gen}$, $e_1^{gen}$)"),
                   lambda objs, mask: abs(delta_phi(objs["genEs"][mask, 1].phi,
                                                    objs["genEs"][mask, 0].phi))),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_genE_dPt": h.Histogram(
        [
            # abs(dEta(subleading gen E, leading gen E))
            h.Axis(hist.axis.Regular(50, 0, 100, name="genE_genE_dPt",
                                     label=r"$\Delta\, p_T$($e_0^{gen}$, $e_1^{gen}$)"),
                   lambda objs, mask: abs(objs["genEs"][mask, 1].pt
                                          - objs["genEs"][mask, 0].pt)),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_genE_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="genE_genE_pt"),
                   lambda objs, mask: objs["genEs"][mask, :2].sum().pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_leading_vs_subleading_vx": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_vx", label=r"$v_x(e_0^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 0].vx),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_vx", label=r"$v_x(e_1^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 1].vx),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_leading_vs_subleading_vy": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_vy", label=r"$v_y(e_0^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 0].vy),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_vy", label=r"$v_y(e_1^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 1].vy),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_leading_vs_subleading_vz": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_vz", label=r"$v_z(e_0^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 0].vz),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_vz", label=r"$v_z(e_1^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 1].vz),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genE_leading_vs_subleading_dxy": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_dxy", label=r"$d_{xy}(e_0^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 0].dxy),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_dxy", label=r"$d_{xy}(e_1^{gen})$"),
                  lambda objs, mask: objs["genEs"][mask, 1].dxy),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    # genmuon
    "genMu_n": obj_attr("genMus", "n"),
    "genMu_pt": obj_attr("genMus", "pt"),
    "genMu_pt_highRange": obj_attr("genMus", "pt", xmax=700),
    "genMu_dxy": obj_attr("genMus", "dxy", absval=True, xmax=10, nbins=100),
    "genMu_vz": obj_attr("genMus", "vz", absval=True, xmax=100, nbins=100),
    "genMu_dxy_lowRange": obj_attr("genMus", "dxy", absval=True, xmax=1, nbins=100),
    "genMu_dxy_XLowRange": obj_attr("genMus", "dxy", absval=True, xmax=0.1, nbins=100),
    "genMu_dxy_XXLowRange": obj_attr("genMus", "dxy", absval=True, xmax=0.01, nbins=100),
    "genMu_matched_muon_pt":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name="genMu_matched_muon_pt",
                                     label="genMu_matched_muon_pt"),
                   lambda objs, mask: objs["muons"].matched_gen[objs["muons"].matched_gen.status == 1].pt),
        ],
    ),
    "genMu_matched_leading_muon_pt":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name="genMu_matched_leading_muon_pt",
                                     label="genMu_matched_leading_muon_pt"),
                   lambda objs, mask: objs["muons"][mask, 0].matched_gen[objs["muons"][mask, 0].matched_gen.status == 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["muons"]) > 0,
    ),
    "genMu_matched_muon_dxy":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genMu_matched_muon_dxy",
                                     label="genMu_matched_muon_dxy"),
                   lambda objs, mask: abs(dxy(objs["muons"].matched_gen[objs["muons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genMu_matched_muon_dxy_lowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.05, name="genMu_matched_muon_dxy",
                                     label="genMu_matched_muon_dxy"),
                   lambda objs, mask: abs(dxy(objs["muons"].matched_gen[objs["muons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genMu_matched_muon_dxy_XLowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genMu_matched_muon_dxy",
                                     label="genMu_matched_muon_dxy"),
                   lambda objs, mask: abs(dxy(objs["muons"].matched_gen[objs["muons"].matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genMu_matched_lj_muon_dxy":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genMu_matched_lj_muon_dxy",
                                     label="genMu_matched_lj_muon_dxy"),
                   lambda objs, mask: abs(dxy(objs["mu_ljs"].pfMuons.matched_gen[objs["mu_ljs"].pfMuons.matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genMu_matched_lj_muon_dxy_lowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.05, name="genMu_matched_lj_muon_dxy",
                                     label="genMu_matched_lj_muon_dxy"),
                   lambda objs, mask: abs(dxy(objs["mu_ljs"].pfMuons.matched_gen[objs["mu_ljs"].pfMuons.matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genMu_matched_lj_muon_dxy_XLowRange":  h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genMu_matched_lj_muon_dxy",
                                     label="genMu_matched_lj_muon_dxy"),
                   lambda objs, mask: abs(dxy(objs["mu_ljs"].pfMuons.matched_gen[objs["mu_ljs"].pfMuons.matched_gen.status == 1], ref=objs["pvs"]))),
        ],
    ),
    "genMu_matched_muon_status":  h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 50, name="genMu_matched_muon_status",
                                     label="genMu_matched_muon_status"),
                   lambda objs, mask: objs["muons"].matched_gen.status),
        ],
    ),
    "genMu0_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 200, name="genMu0_pt",
                                     label=r"Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 0,
    ),
    "genMu0_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genMu0_dxy",
                                     label=r"Leading gen-level muon $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genMus"][mask, 0], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 0,
    ),
    "genMu0_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genMu0_dxy",
                                     label=r"Leading gen-level muon $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genMus"][mask, 0], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 0,
    ),
    "genMu0_pt_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(70, 0, 700, name="genMu0_pt",
                                     label=r"Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 0,
    ),
    "genMu1_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="genMu1_pt",
                                     label=r"Sub-leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.1, name="genMu1_dxy",
                                     label=r"Sub-leading gen-level muon $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genMus"][mask, 1], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_dxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 0.01, name="genMu1_dxy",
                                     label=r"Sub-leading gen-level muon $d_{xy}$ [cm]"),
                   lambda objs, mask: abs(dxy(objs["genMus"][mask, 1], ref=objs["pvs"][mask]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_pt_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(70, 0, 700, name="genMu1_pt",
                                     label=r"Sub-leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_eta_phi": obj_eta_phi("genMus"),
    "genMu_parent_absPdgId": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 50, name="genMu_parent_absPdgId"),
                   lambda objs, mask: abs(objs["genMus"].parent.pdgId)),
        ],
    ),
    # genmuon-genmuon
    "genMu_genMu_dR": h.Histogram(
        [
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(50, 0, 1.0, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(
                       objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_genMu_dR_lowRange": h.Histogram(
        [
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(50, 0, 0.5, name="genMu_genMu_dR_lowRange",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(
                       objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_genMu_dR_XLowRange": h.Histogram(
        [
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(50, 0, 0.1, name="genMu_genMu_dR_lowRange",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(
                       objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_genMu_dR_XXLowRange": h.Histogram(
        [
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(50, 0, 0.04, name="genMu_genMu_dR_lowRange",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(
                       objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_genMu_dEta": h.Histogram(
        [
            # abs(dEta(subleading gen Mu, leading gen Mu))
            h.Axis(hist.axis.Regular(50, 0, 1.0, name="genMu_genMu_dEta",
                                     label=r"$\Delta\, \eta$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: abs(objs["genMus"][mask, 1].eta
                                          - objs["genMus"][mask, 0].eta)),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_genMu_dPhi": h.Histogram(
        [
            # Wrapped |Delta phi|; retain the 0..1 rad zoom range.
            h.Axis(hist.axis.Regular(50, 0, 1.0, name="genMu_genMu_dPhi",
                                     label=r"$|\Delta\phi|$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: abs(delta_phi(objs["genMus"][mask, 1].phi,
                                                    objs["genMus"][mask, 0].phi))),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_leading_vs_subleading_phi": h.Histogram(
        [

            h.Axis(hist.axis.Regular(50, -7, 7, name="leading_Phi",label=r"$\phi(\mu_0^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 0].phi),
            h.Axis(hist.axis.Regular(50, -7, 7, name="subleading_Phi",label=r"$\phi(\mu_1^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 1].phi),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_leading_vs_subleading_eta": h.Histogram(
        [

            h.Axis(hist.axis.Regular(50, -7, 7, name="leading_Eta",label=r"$\eta(\mu_0^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 0].eta),
            h.Axis(hist.axis.Regular(50, -7, 7, name="subleading_Eta",label=r"$\eta(\mu_1^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 1].eta),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_leading_vs_subleading_vx": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_vx", label=r"$v_x(\mu_0^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 0].vx),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_vx", label=r"$v_x(\mu_1^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 1].vx),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_leading_vs_subleading_vy": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_vy", label=r"$v_y(\mu_0^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 0].vy),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_vy", label=r"$v_y(\mu_1^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 1].vy),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_leading_vs_subleading_vz": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_vz", label=r"$v_z(\mu_0^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 0].vz),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_vz", label=r"$v_z(\mu_1^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 1].vz),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_leading_vs_subleading_dxy": h.Histogram(
        [

            h.Axis(hist.axis.Regular(100, -500, 500, name="leading_dxy", label=r"$d_{xy}(\mu_0^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 0].dxy),
            h.Axis(hist.axis.Regular(100, -500, 500, name="subleading_dxy", label=r"$d_{xy}(\mu_1^{gen})$"),
                  lambda objs, mask: objs["genMus"][mask, 1].dxy),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu_genMu_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="genMu_genMu_pt"),
                   lambda objs, mask: objs["genMus"][mask, :2].sum().pt),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    # per-dark-photon daughter-pair opening angle (collimation)
    "genA_toMu_daughters_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1.0, name="genA_toMu_daughters_dR",
                                     label=r"$\Delta R(\mu, \mu)$ from same $Z_d$"),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toMu")),
        ],
    ),
    "genA_toMu_daughters_dR_logx": h.Histogram(
        [
            h.Axis(hist.axis.Regular(80, 1e-4, 1.0, name="genA_toMu_daughters_dR_logx",
                                     label=r"$\Delta R(\mu, \mu)$ from same $Z_d$",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toMu")),
        ],
    ),
    "genA_toMu_daughters_dR_vs_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(60, 5, 1000, name="genA_toMu_pt",
                                     label=r"$Z_d \rightarrow \mu\mu$ $p_{T}$ [GeV]",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: decayed_daughter_pairs(objs, mask, "genAs_toMu").pt),
            h.Axis(hist.axis.Regular(60, 1e-4, 1.0, name="genA_toMu_daughters_dR",
                                     label=r"$\Delta R(\mu, \mu)$ from same $Z_d$",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toMu")),
        ],
    ),
    # displacement against collimation, per decayed dark photon: both axes are
    # filled from the same decayed_daughter_pairs selection, so an entry is one
    # dark photon and the pair of axes is a genuine joint distribution
    "genA_toMu_lxy_vs_daughters_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 500, name="genA_toMu_lxy",
                                     label=r"$Z_d \rightarrow \mu\mu$ $l_{xy}$ [cm]"),
                   lambda objs, mask: lxy(decayed_daughter_pairs(objs, mask, "genAs_toMu"))),
            h.Axis(hist.axis.Regular(48, 1e-4, 1.0, name="genA_toMu_daughters_dR",
                                     label=r"$\Delta R(\mu, \mu)$ from same $Z_d$",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toMu")),
        ],
    ),
    # the same for dark photons decaying to electrons
    "genA_toE_lxy_vs_daughters_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 500, name="genA_toE_lxy",
                                     label=r"$Z_d \rightarrow ee$ $l_{xy}$ [cm]"),
                   lambda objs, mask: lxy(decayed_daughter_pairs(objs, mask, "genAs_toE"))),
            h.Axis(hist.axis.Regular(48, 1e-4, 1.0, name="genA_toE_daughters_dR",
                                     label=r"$\Delta R(e, e)$ from same $Z_d$",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toE")),
        ],
    ),
    # Probes of the lepton-jet control samples (sidm/studies/systematics/lj_reco_efficiency.md),
    # one entry per probe. passing is 1 when a selected lepton jet of the tested type lies within
    # dR < 0.2 of the probe; the efficiency is the passing fraction. Each probe definition keeps
    # only its own mass window, so nothing else of the event's mass spectrum is filled.
    "lj_cr_zmmg_probes": zmmg_probe_hist(),
    "lj_cr_jpsi_probes": jpsi_probe_hist(),
    # the versions without another lepton jet, which a data campaign fills (objects._alone)
    "lj_cr_zmmg_probes_alone": zmmg_probe_hist(alone=True),
    "lj_cr_jpsi_probes_alone": jpsi_probe_hist(alone=True),
    # the purer Z -> mumu gamma probes (final-state radiation) and the J/psi probes against the
    # displacement of their dimuon vertex, in data and simulation
    "lj_cr_zmmg_fsr_probes_alone": zmmg_probe_hist(alone=True, fsr=True),
    "lj_cr_jpsi_vertex_probes_alone": jpsi_vertex_probe_hist(alone=True),
    # their generator truth, simulation only: never add these to a data campaign
    "lj_cr_zmmg_probes_alone_gen": zmmg_probe_hist(alone=True, gen=True),
    "lj_cr_zmmg_fsr_probes_alone_gen": zmmg_probe_hist(alone=True, fsr=True, gen=True),
    "lj_cr_jpsi_probes_alone_gen": jpsi_gen_probe_hist(alone=True),
    # the DSA-muon reconstruction and selection of prompt muons (lj_reco_efficiency.md)
    "dsa_cr_z_probes_alone": dsa_z_probe_hist(alone=True),
    "dsa_cr_jpsi_probes_alone": dsa_jpsi_probe_hist(alone=True),
    # the same probes in simulation with an sf axis: each passing probe weighted by the scale
    # factors of the constituents of its lepton jet (or of its DSA muons), with the event weight
    # left without object scale factors (a campaign with event-level corrections only), so the
    # passing fraction is the one with the corrections applied (lj_reco_efficiency.md, step 3)
    "lj_cr_jpsi_probes_alone_sf": jpsi_probe_hist(alone=True, sf=True),
    "lj_cr_jpsi_vertex_probes_alone_sf": jpsi_vertex_probe_hist(alone=True, sf=True),
    "lj_cr_zmmg_fsr_probes_alone_sf": zmmg_probe_hist(alone=True, fsr=True, sf=True),
    "dsa_cr_z_probes_alone_sf": dsa_z_probe_hist(alone=True, sf=True),
    "dsa_cr_jpsi_probes_alone_sf": dsa_jpsi_probe_hist(alone=True, sf=True),
    # the FSR probes with their pixel seed and what the lepton jet that makes them pass is made
    # of, for the pixel-seed veto of the lepton-jet photons (simulation only)
    "lj_cr_zmmg_fsr_probes_alone_seed": zmmg_probe_seed_hist(),
    # the trigger efficiency (sidm/studies/systematics/trigger_efficiency.md): the signal without
    # the trigger (simulation only: never add these to a data campaign), and Z -> mumu and
    # J/psi -> mumu against a reference trigger, in data and simulation
    "trigger_sr_muons": trigger_sr_muons_hist(),
    "trigger_sr_displacement": trigger_sr_displacement_hist(),
    "trigger_z_probes_alone": trigger_z_probe_hist(),
    "trigger_jpsi_probes_alone": trigger_jpsi_probe_hist(),
    "trigger_sr_dR_fine": trigger_sr_dR_fine_hist(),
    "trigger_sr_gen_dR": trigger_sr_gen_dR_hist(),
    "trigger_sr_levels": trigger_sr_levels_hist(),
    # the EGamma cross-check: Z -> mumu and J/psi -> mumu against the EGamma reference, in data
    # (the EGamma dataset) and simulation
    "trigger_z_probes_egamma": trigger_z_egamma_hist(),
    "trigger_jpsi_probes_egamma": trigger_jpsi_egamma_hist(),
    "genA_toE_daughters_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1.0, name="genA_toE_daughters_dR",
                                     label=r"$\Delta R(e, e)$ from same $Z_d$"),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toE")),
        ],
    ),
    "genA_toE_daughters_dR_logx": h.Histogram(
        [
            h.Axis(hist.axis.Regular(80, 1e-4, 1.0, name="genA_toE_daughters_dR_logx",
                                     label=r"$\Delta R(e, e)$ from same $Z_d$",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toE")),
        ],
    ),
    "genA_toE_daughters_dR_vs_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(60, 5, 1000, name="genA_toE_pt",
                                     label=r"$Z_d \rightarrow ee$ $p_{T}$ [GeV]",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: decayed_daughter_pairs(objs, mask, "genAs_toE").pt),
            h.Axis(hist.axis.Regular(60, 1e-4, 1.0, name="genA_toE_daughters_dR",
                                     label=r"$\Delta R(e, e)$ from same $Z_d$",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toE")),
        ],
    ),
    # invariant mass of the visible (status-1) signal final state
    "gen4Mu_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(120, 0, 1200, name="gen4Mu_invmass",
                                     label=r"$m(4\mu)$ [GeV]"),
                   lambda objs, mask: withMass(objs["genMus"][mask, :4], 0.105658).sum().mass),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 3,
    ),
    "gen2Mu2E_invmass": h.Histogram(
        [
            h.Axis(hist.axis.Regular(120, 0, 1200, name="gen2Mu2E_invmass",
                                     label=r"$m(2\mu 2e)$ [GeV]"),
                   lambda objs, mask: (withMass(objs["genMus"][mask, :2], 0.105658).sum()
                                       + withMass(objs["genEs"][mask, :2], 0.000511).sum()).mass),
        ],
        evt_mask=lambda objs: (ak.num(objs["genMus"]) > 1) & (ak.num(objs["genEs"]) > 1),
    ),
    # leading/subleading reco muon pT (trigger-threshold context)
    "muon0_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name="muon0_pt",
                                     label=r"Leading PF muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["muons"][mask, 0].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["muons"]) > 0,
    ),
    "muon1_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name="muon1_pt",
                                     label=r"Sub-leading PF muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["muons"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["muons"]) > 1,
    ),
    "dsaMuon0_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name="dsaMuon0_pt",
                                     label=r"Leading DSA muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["dsaMuons"][mask, 0].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["dsaMuons"]) > 0,
    ),
    "dsaMuon1_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 100, name="dsaMuon1_pt",
                                     label=r"Sub-leading DSA muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["dsaMuons"][mask, 1].pt),
        ],
        evt_mask=lambda objs: ak.num(objs["dsaMuons"]) > 1,
    ),
    #dsamuon-genAs_toMu
    "dsamuon_absd0_genAs_toMu_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsamuon_absd0",
                                     label=r"dsa muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"].d0)),
            h.Axis(hist.axis.Regular(25, 0,400, name="genA_lxy"),
                   #Added the function ak.ones_like to match delta R array with the d0 array.
                   lambda objs, mask: lxy(objs["genAs_toMu"])[:,0]*ak.ones_like(objs["dsaMuons"].d0)),
        ],
        evt_mask=lambda objs: ak.num(objs["genAs_toMu"]) > 0,
    ),
    #dsamuon-genmuon
    "dsaMuon_absD0_genMus_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   #Added the function ak.ones_like to match delta R array with the d0 array.
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(
                       objs["genMus"][mask, 0])*ak.ones_like(objs["dsaMuons"].d0)),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1
    ),
    "leadingDsaMuon_absD0_genMus_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"Leading DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"][mask, 0].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ((ak.num(objs["genMus"]) > 1) & (ak.num(objs["dsaMuons"]) > 0))
    ),
    "subLeadingDsaMuon_absD0_genMus_dR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"Sub Leading DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"][mask, 1].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ((ak.num(objs["genMus"]) > 1) & (ak.num(objs["dsaMuons"]) > 1))
    ),
    "dsaMuon_absD0_genMus_dR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   #Added the function ak.ones_like to match delta R array with the d0 array.
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(
                       objs["genMus"][mask, 0])*ak.ones_like(objs["dsaMuons"].d0)),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1
    ),
    "leadingDsaMuon_absD0_genMus_dR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"Leading DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"][mask, 0].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ((ak.num(objs["genMus"]) > 1) & (ak.num(objs["dsaMuons"]) > 0))
    ),
    "subLeadingDsaMuon_absD0_genMus_dR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"Sub Leading DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"][mask, 1].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ((ak.num(objs["genMus"]) > 1) & (ak.num(objs["dsaMuons"]) > 1))
    ),
    "dsaMuon_absD0_genMus_dR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.03, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   #Added the function ak.ones_like to match delta R array with the d0 array.
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(
                       objs["genMus"][mask, 0])*ak.ones_like(objs["dsaMuons"].d0)),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1
    ),
    "leadingDsaMuon_absD0_genMus_dR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"Leading DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"][mask, 0].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.03, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ((ak.num(objs["genMus"]) > 1) & (ak.num(objs["dsaMuons"]) > 0))
    ),
    "subLeadingDsaMuon_absD0_genMus_dR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 200, name="dsaMuon_absD0",
                                     label=r"Sub Leading DSA muon $|d_0|$ [cm]"),
                   lambda objs, mask: abs(objs["dsaMuons"][mask, 1].d0)),
            # dR(subleading gen Mu, leading gen Mu)
            h.Axis(hist.axis.Regular(25, 0, 0.03, name="genMu_genMu_dR",
                                     label=r"$\Delta R$($\mu_0^{gen}$, $\mu_1^{gen}$)"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ((ak.num(objs["genMus"]) > 1) & (ak.num(objs["dsaMuons"]) > 1))
    ),
    # dsamuon-genmuon, dR 0.4 window
    "dsaMuon_genMu_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="dsaMuon_genMu_ptRatio"),
                   lambda objs, mask: objs["dsaMuons"].pt
                       / objs["dsaMuons"].nearest(objs["genMus"], threshold=0.4).pt),
        ],
    ),
    "dsaMuon0_genMu_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="dsaMuon0_genMu_ptRatio"),
                   lambda objs, mask: (objs["dsaMuons"][mask, 0:1].pt
                       / objs["dsaMuons"][mask, 0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: ak.num(matched(objs["dsaMuons"] ,objs["genMus"], 0.4)) > 0,
    ),
    "dsaMuon1_genMu_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="dsaMuon1_genMu_ptRatio"),
                   lambda objs, mask: (objs["dsaMuons"][mask, 1:2].pt
                       / objs["dsaMuons"][mask, 1:2].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: ak.num(matched(objs["dsaMuons"], objs["genMus"], 0.4)) > 1,
    ),
    # pfmuon-genmuon, dR 0.4 window
    "pfMuon_genMu_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="pfMuon_genMu_ptRatio"),
                   lambda objs, mask: objs["muons"].pt
                       / objs["muons"].nearest(objs["genMus"], threshold=0.4).pt),
        ],
    ),
    "pfMuon0_genMu_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="pfMuon0_genMu_ptRatio"),
                   lambda objs, mask: (objs["muons"][mask,0:1].pt
                       / objs["muons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: ak.num(matched(objs["muons"], objs["genMus"], 0.4)) > 0,
    ),
    "pfMuon1_genMu_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="pfMuon1_genMu_ptRatio"),
                   lambda objs, mask: (objs["muons"][mask,1:2].pt
                       / objs["muons"][mask,1:2].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: ak.num(matched(objs["muons"], objs["genMus"], 0.4)) > 1,
    ),
    # gen dark photons (A)
    "genAs_n": obj_attr("genAs", "n"),
    "genAs_toMu_n": obj_attr("genAs_toMu", "n"),
    "genAs_toE_n": obj_attr("genAs_toE", "n"),
    "genAs_pt": obj_attr("genAs", "pt", xmax=200),
    "genAs_pt_highRange": obj_attr("genAs", "pt", xmax=700),
    "genAs_eta_phi": obj_eta_phi("genAs"),
    "genAs_toMu_matched_muLj_n": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="genA_n"),
                   lambda objs, mask: ak.num(derived_objs["genAs_toMu_matched_muLj"](objs, 0.4)))
        ],
    ),
    "genAs_toE_matched_egmLj_n": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="genA_n"),
                   lambda objs, mask: ak.num(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4)))
        ],
    ),
    "genAs_x_y": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0.000, 0.025, name="genAs_x"),
                   lambda objs, mask: objs["genAs"].vx),
            h.Axis(hist.axis.Regular(100, 0.025, 0.050, name="genAs_y"),
                   lambda objs, mask: objs["genAs"].vy),
        ],
    ),
    "genAs_children_x_y": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -200, 200, name="genAs_children_x"),
                   lambda objs, mask: objs["genAs"].children.vx),
            h.Axis(hist.axis.Regular(100, -200, 200, name="genAs_children_y"),
                   lambda objs, mask: objs["genAs"].children.vy),
        ],
    ),
    "genAs_lxy": obj_attr("genAs", "lxy", xmax=500),
    "genAs_lxy_lowRange": obj_attr("genAs", "lxy", xmax=10),
    "genAs_lxyz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(240, 1e-7, 1e5, name="genAs_lxyz",
                                     label=r"$Z_d$ $L_{xyz}$ (cm)",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: lxyz(objs["genAs"])),
        ],
    ),
    "genAs_lxyz_proper": h.Histogram(
        [
            h.Axis(hist.axis.Regular(300, 1e-7, 1e3, name="genAs_lxyz_proper",
                                     label=r"$Z_d$ proper $L_{xyz}/\beta\gamma$ (cm)",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: lxyz_proper(objs["genAs"])),
        ],
    ),
    "genAs_betagamma": h.Histogram(
        [
            h.Axis(hist.axis.Regular(120, 1e0, 1e4, name="genAs_betagamma",
                                     label=r"$Z_d$ $\beta\gamma$",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: betagamma(objs["genAs"])),
        ],
    ),
    "genAs_children_n": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="genAs_children_n"),
                   lambda objs, mask: ak.num(objs["genAs"].children)),
        ],
    ),
    "genAs_children_absPdgId": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 50, name="genAs_children_absPdgId"),
                   lambda objs, mask: abs(objs["genAs"].children.pdgId)),
        ],
    ),
    "genAs_toMu_lxy": obj_attr("genAs_toMu", "lxy", xmax=500, nbins=100),
    "genAs_toMu_lxy_lowRange": obj_attr("genAs_toMu", "lxy", xmax=20, nbins=100),
    "genAs_toMu_lxyz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(240, 1e-7, 1e5, name="genAs_toMu_lxyz",
                                     label=r"$Z_d\rightarrow\mu\mu$ $L_{xyz}$ (cm)",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: lxyz(objs["genAs_toMu"])),
        ],
    ),
    "genAs_toMu_lxyz_proper": h.Histogram(
        [
            h.Axis(hist.axis.Regular(300, 1e-7, 1e3, name="genAs_toMu_lxyz_proper",
                                     label=r"$Z_d\rightarrow\mu\mu$ proper $L_{xyz}/\beta\gamma$ (cm)",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: lxyz_proper(objs["genAs_toMu"])),
        ],
    ),
    "genAs_toMu_pt": obj_attr("genAs_toMu", "pt", xmax=200, nbins=50),
    "genAs_toMu_pt_highRange": obj_attr("genAs_toMu", "pt", xmax=700, nbins=200),
    "genAs_toMu_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -3, 3, name=r"$Z_d$ $\eta$"),
                   lambda objs, mask: objs["genAs_toMu"].eta ),
        ],
    ),
    "genAs_toE_lxy": obj_attr("genAs_toE", "lxy", xmax=150, nbins=30),
    "genAs_toE_lxy_highRange": obj_attr("genAs_toE", "lxy", xmax=500),
    "genAs_toE_lxy_lowRange": obj_attr("genAs_toE", "lxy", xmax=20),
    "genAs_toE_lxyz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(240, 1e-7, 1e5, name="genAs_toE_lxyz",
                                     label=r"$Z_d\rightarrow ee$ $L_{xyz}$ (cm)",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: lxyz(objs["genAs_toE"])),
        ],
    ),
    "genAs_toE_lxyz_proper": h.Histogram(
        [
            h.Axis(hist.axis.Regular(300, 1e-7, 1e3, name="genAs_toE_lxyz_proper",
                                     label=r"$Z_d\rightarrow ee$ proper $L_{xyz}/\beta\gamma$ (cm)",
                                     transform=hist.axis.transform.log),
                   lambda objs, mask: lxyz_proper(objs["genAs_toE"])),
        ],
    ),
    "genAs_toE_lxy_midRange": obj_attr("genAs_toE", "lxy", xmin=40, xmax=80),
    "genAs_toE_lxy_ecal": obj_attr("genAs_toE", "lxy", xmin=125, xmax=135),
    "genAs_toE_pt": obj_attr("genAs_toE", "pt", xmax=200, nbins=50),
    "genAs_toE_pt_highRange": obj_attr("genAs_toE", "pt", xmax=700, nbins=200),
    "genAs_toE_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -3, 3, name=r"$Z_d$ $\eta$"),
                   lambda objs, mask: objs["genAs_toE"].eta ),
        ],
    ),
    "genAs_matched_lj_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_matched_lj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toMu_matched_lj_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_toMu_matched_lj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toE_matched_lj_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_toE_matched_lj"](objs, 0.4)) ),
        ],
    ),
    "genAs_matched_muLj_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_matched_muLj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toMu_matched_muLj_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_toMu_matched_muLj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toMu_matched_muLj_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name=r"$Z_d$ $p_T$ $(GeV)$"),
                   lambda objs, mask: abs(derived_objs["genAs_toMu_matched_muLj"](objs, 0.4).pt) ),
        ],
    ),
    "genAs_toMu_matched_muLj_pt_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(140, 0, 700, name=r"$Z_d$ $p_T$ $(GeV)$"),
                   lambda objs, mask: abs(derived_objs["genAs_toMu_matched_muLj"](objs, 0.4).pt) ),
        ],
    ),
    "genAs_toMu_matched_muLj_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -3, 3, name=r"$Z_d$ $\eta$"),
                   lambda objs, mask: derived_objs["genAs_toMu_matched_muLj"](objs, 0.4).eta ),
        ],
    ),
    "genAs_matched_egmLj_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_matched_egmLj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toE_matched_egmLj_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 500, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toE_matched_egmLj_lxy_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 20, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toE_matched_egmLj_lxy_midRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 40, 80, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4)) ),
        ],
    ),
    "genAs_toE_matched_egmLj_lxy_ecal": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 125, 135, name=r"$Z_d$ $L_{xy}$ $(cm)$"),
                   lambda objs, mask: lxy(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4)) ),
        ],
    ),
    "genAs_matched_lj_n": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="genAs_matched_lj_n"),
                   lambda objs, mask: ak.num(derived_objs["genAs_matched_lj"](objs, 0.4)) ),
        ],
    ),
    "genAs_matched_lj_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name=r"$Z_d$ $p_T$ $(GeV)$"),
                   lambda objs, mask: abs(derived_objs["genAs_matched_lj"](objs, 0.4).pt) ),
        ],
    ),
    "genAs_matched_lj_pt_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(140, 0, 700, name=r"$Z_d$ $p_T$ $(GeV)$"),
                   lambda objs, mask: abs(derived_objs["genAs_matched_lj"](objs, 0.4).pt) ),
        ],
    ),
    "genAs_matched_lj_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -3, 3, name=r"$Z_d$ $\eta$"),
                   lambda objs, mask: derived_objs["genAs_matched_lj"](objs, 0.4).eta ),
        ],
    ),
    "genAs_toE_matched_egmLj_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name=r"$Z_d$ $p_T$ $(GeV)$"),
                   lambda objs, mask: abs(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4).pt) ),
        ],
    ),
    "genAs_toE_matched_egmLj_pt_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(140, 0, 700, name=r"$Z_d$ $p_T$ $(GeV)$"),
                   lambda objs, mask: abs(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4).pt) ),
        ],
    ),
    "genAs_toE_matched_egmLj_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -3, 3, name=r"$Z_d$ $\eta$"),
                   lambda objs, mask: derived_objs["genAs_toE_matched_egmLj"](objs, 0.4).eta ),
        ],
    ),
    "genAs_pt_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs"].pt)),
            h.Axis(hist.axis.Regular(250, 0, 500, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs"])),
        ],
    ),
    "genMu0_pt_MuMudR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 200, name="genMu0_pt",
                                     label=r"Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu0_pt_MuMudR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 200, name="genMu0_pt",
                                     label=r"Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu0_pt_MuMudR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 200, name="genMu0_pt",
                                     label=r"Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
            h.Axis(hist.axis.Regular(25, 0, 0.04, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu0_pt_highRange_MuMudR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 700, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
            h.Axis(hist.axis.Regular(20, 0, 0.25, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu0_pt_highRange_MuMudR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 700, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
            h.Axis(hist.axis.Regular(20, 0, 0.06, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu0_pt_highRange_MuMudR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 700, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 0].pt),
            h.Axis(hist.axis.Regular(10, 0, 0.01, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_pt_MuMudR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 200, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_pt_MuMudR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 200, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_pt_MuMudR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 200, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
            h.Axis(hist.axis.Regular(25, 0, 0.04, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_pt_highRange_MuMudR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 700, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
            h.Axis(hist.axis.Regular(20, 0, 0.25, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_pt_highRange_MuMudR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 700, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
            h.Axis(hist.axis.Regular(20, 0, 0.06, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genMu1_pt_highRange_MuMudR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 700, name="genMu0_pt",
                                     label=r"Sub-Leading gen-level muon $p_{T}$ [GeV]"),
                   lambda objs, mask: objs["genMus"][mask, 1].pt),
            h.Axis(hist.axis.Regular(10, 0, 0.01, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_pt_MuMudR_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toMu"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_pt_MuMudR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toMu"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_pt_MuMudR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toMu"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.04, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_lxy_MuMudR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,400, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toMu"])),
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_lxy_MuMudR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,400, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toMu"])),
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_lxy_MuMudR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,400, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toMu"])),
            h.Axis(hist.axis.Regular(25, 0, 0.04, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_lxy_pt_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 400, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toMu"])),
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toMu"].pt)),
        ],
    ),
    "genAs_toE_pt_EEdR_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toE"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genE_genE_dR_lowRange"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genAs_toE_pt_EEdR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toE"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genE_genE_dR_lowRange"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genAs_toE_pt_EEdR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toE"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.04, name="genE_genE_dR_lowRange"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genAs_toE_lxy_EEdR": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,150, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toE"])),
            h.Axis(hist.axis.Regular(25, 0, 0.4, name="genE_genE_dR_lowRange"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genAs_toE_lxy_EEdR_XLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,150, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toE"])),
            h.Axis(hist.axis.Regular(25, 0, 0.1, name="genE_genE_dR_lowRange"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genAs_toE_lxy_EEdR_XXLowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,150, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toE"])),
            h.Axis(hist.axis.Regular(25, 0, 0.04, name="genE_genE_dR_lowRange"),
                   lambda objs, mask: objs["genEs"][mask, 1].delta_r(objs["genEs"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs"]) > 1,
    ),
    "genAs_toE_lxy_pt_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 150, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toE"])),
            h.Axis(hist.axis.Regular(25, 0,200, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toE"].pt)),
        ],
    ),
    "genAs_toE_pt_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(140, 0,700, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toE"].pt)),
            h.Axis(hist.axis.Regular(50, 0, 200, name="genAs_lxy"),
                   lambda objs, mask: lxy(objs["genAs_toE"])),
        ],
    ),
    "genAs_toE_matched_egmLj_pt_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(140, 0, 700, name="genAs_pt"),
                   lambda objs, mask: abs(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4).pt)),
            h.Axis(hist.axis.Regular(50, 0, 200, name="genAs_lxy"),
                   lambda objs, mask: lxy(derived_objs["genAs_toE_matched_egmLj"](objs, 0.4))),
        ],
    ),
    "genAs_toMu_pt_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 500, name="genAs_lxy", label =r"$Z_d$ $L_{xy}$"),
                   lambda objs, mask: lxy(objs["genAs_toMu"])),
            h.Axis(hist.axis.Regular(50, 0,700, name="genAs_pt", label =r"$Z_d$ $p_T$"),
                   lambda objs, mask: abs(objs["genAs_toMu"].pt)),
        ],
    ),
    "genAs_toMu_matched_muLj_pt_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 500, name="genAs_lxy"),
                   lambda objs, mask: lxy(derived_objs["genAs_toMu_matched_muLj"](objs, 0.4))),
            h.Axis(hist.axis.Regular(140, 0, 700, name="genAs_pt", label =r"$Z_d$ $p_T$"),
                   lambda objs, mask: abs(derived_objs["genAs_toMu_matched_muLj"](objs, 0.4).pt)),
        ],
    ),
    "genAs_toMu_pt_MuMudR_highRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,700, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toMu"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.3, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    "genAs_toMu_pt_highRange_MuMudR_lowRange": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0,700, name="genAs_pt"),
                   lambda objs, mask: abs(objs["genAs_toMu"].pt)),
            h.Axis(hist.axis.Regular(25, 0, 0.04, name="genMu_genMu_dR_lowRange"),
                   lambda objs, mask: objs["genMus"][mask, 1].delta_r(objs["genMus"][mask, 0])),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus"]) > 1,
    ),
    # genA-genA
    "genAs_genAs_absdphi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, math.pi, name="genAs_genAs_absdphi",
                                     label=r"|$\Delta\phi$ between $Z_d$|"),
                   lambda objs, mask: abs(objs["genAs"][mask, 1].delta_phi(objs["genAs"][mask, 0]))),
        ],
        evt_mask=lambda objs: ak.num(objs["genAs"]) > 1,
    ),
    # genA-LJ
    "genAs_lj_dR": h.Histogram(
        [
            # dR(A, nearest LJ)
            h.Axis(hist.axis.Regular(200, 0, 2*math.pi, name="genAs_lj_dR"),
                   lambda objs, mask: dR(objs["genAs"], objs["ljs"]))
        ],
    ),
    "genAs_toE_lj_dR": h.Histogram(
        [
            # dR(A, nearest LJ)
            h.Axis(hist.axis.Regular(200, 0, 2*math.pi, name="genAs_toE_lj_dR"),
                   lambda objs, mask: dR(objs["genAs_toE"], objs["ljs"]))
        ],
    ),
    "genAs_lj_dR_lowRange": h.Histogram(
        [
            # dR(A, nearest LJ)
            h.Axis(hist.axis.Regular(200, 0, 1.0, name="genAs_lj_dR_lowRange"),
                   lambda objs, mask: dR(objs["genAs"], objs["ljs"]))
        ],
    ),
    # genA - LJ 0.4 matching radius, pT Ratios
    "genA_lj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_lj_ptRatio",
                   label=r"Lepton Jet pT / (closest) $Z_d$ pT"),
                   lambda objs, mask: objs["ljs"].pt
                       / objs["ljs"].nearest(objs["genAs"], threshold=0.4).pt),
        ],
    ),
    "genA_egmLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_egmLj_ptRatio",
                   label=r"EGM Lepton Jet pT / (closest) $Z_d$ pT"),
                   lambda objs, mask: objs["egm_ljs"].pt
                       / objs["egm_ljs"].nearest(objs["genAs_toE"], threshold=0.4).pt),
        ],
    ),
    "genA_oneElectronLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_oneElectronLj_ptRatio",
                   label=r"(1) Electron Lepton Jet / (closest) $Z_d$ pT"),
                   lambda objs, mask: derived_objs["n_electron_ljs"](objs, 1).pt
                       / derived_objs["n_electron_ljs"](objs, 1).nearest(objs["genAs_toE"], threshold=0.4).pt),
        ],
    ),
    "genA_twoElectronLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_twoElectronLj_ptRatio",
                   label=r"(2) Electron Lepton Jet / (closest) $Z_d$ pT"),
                   lambda objs, mask: derived_objs["n_electron_ljs"](objs, 2).pt
                       / derived_objs["n_electron_ljs"](objs, 2).nearest(objs["genAs_toE"], threshold=0.4).pt),
        ],
    ),
    "genA_onePhotonLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_onePhotonLj_ptRatio",
                   label=r"(1) Photon Lepton Jet / (closest) $Z_d$ pT"),
                   lambda objs, mask: derived_objs["n_photon_ljs"](objs, 1).pt
                       / derived_objs["n_photon_ljs"](objs, 1).nearest(objs["genAs_toE"], threshold=0.4).pt),
        ],
    ),
    "genA_twoPhotonLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_twoPhotonLj_ptRatio",
                   label=r"(2) Photon Lepton Jet / (closest) $Z_d$ pT"),
                   lambda objs, mask: derived_objs["n_photon_ljs"](objs, 2).pt
                       / derived_objs["n_photon_ljs"](objs, 2).nearest(objs["genAs_toE"], threshold=0.4).pt),
        ],
    ),
    "genA_muLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_muLj_ptRatio",
                   label=r"Muon Lepton Jet pT / (closest) $Z_d$ pT"),
                   lambda objs, mask: objs["mu_ljs"].pt
                       / objs["mu_ljs"].nearest(objs["genAs_toMu"], threshold=0.4).pt),
        ],
    ),
    "genA_dsaMuonLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_dsaMuonLj_ptRatio",
                   label=r"DSA Muon Lepton Jet pT / (closest) $Z_d$ pT"),
                   lambda objs, mask: (objs["dsaMuons"][mask]).nearest(objs["ljs"][mask], threshold=0.4).pt
                       / (objs["dsaMuons"][mask]).nearest(objs["genAs_toMu"][mask], threshold=0.4).pt),
        ],
    ),
    "genA_pfMuonLj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_pfMuonLj_ptRatio",
                   label=r"PF Muon Lepton Jet pT / (closest) $Z_d$ pT"),
                   lambda objs, mask: (objs["muons"][mask]).nearest(objs["ljs"][mask], threshold=0.4).pt
                       / (objs["muons"][mask]).nearest(objs["genAs_toMu"][mask], threshold=0.4).pt),
        ],
    ),
    "genA_dsaMuon0Lj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_dsaMuonLj_ptRatio",
                   label=r"Lead DSA Muon Lepton Jet / (closest) $Z_d$ pT"),
                   lambda objs, mask: ((objs["dsaMuons"][mask, 0:1]).nearest(objs["ljs"][mask], threshold=0.4).pt
                       / (objs["dsaMuons"][mask, 0:1]).nearest(objs["genAs_toMu"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: ((ak.num(matched(objs["dsaMuons"], objs["genAs_toMu"], 0.4)) > 0)
                               & (ak.num(matched(objs["dsaMuons"], objs["ljs"], 0.4)) > 0)),
    ),
    "genA_pfMuon0Lj_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_pfMuonLj_ptRatio",
                   label=r"Lead PF Muon Lepton Jet / (closest) $Z_d$ pT"),
                   lambda objs, mask: ((objs["muons"][mask, 0:1]).nearest(objs["ljs"][mask], threshold=0.4).pt
                       / (objs["muons"][mask, 0:1]).nearest(objs["genAs_toMu"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: ((ak.num(matched(objs["muons"], objs["genAs_toMu"], 0.4)) > 0)
                               & (ak.num(matched(objs["muons"], objs["ljs"], 0.4)) > 0)),
    ),
    "muLj_genA_ptRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2, name="lj_dp_pt_ratio", label=r"Mu-LJ (near DP) PT / DP PT (to $\mu\mu$)"),
                   lambda objs, mask: derived_objs["mu_lj_matched_genAs_toMu"](objs, 0.4)[mask].pt / derived_objs["genAs_toMu_matched_muLj"](objs, 0.4)[mask].pt),
        ],
        evt_mask=lambda objs: (ak.num(derived_objs["mu_lj_matched_genAs_toMu"](objs, 0.4)) == 1),
    ),
    # genA - LJ 0.4 matching radius, LJ Reco Lxy / True Lxy
    "genA_muLj_lxyRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_muLj_lxyRatio",
                                    label=r"Muon Lepton Jet Reco L$_{xy}$ / (closest) $Z_d$ L$_{xy}$"),
                   lambda objs, mask: objs["mu_ljs"].kinvtx.lxy
                       / lxy(objs["mu_ljs"].nearest(objs["genAs"], threshold=0.4))),
        ],
    ),
    "genA_egmLj_lxyRatio": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="genA_egmLj_lxyRatio",
                                    label=r"EGM Lepton Jet Reco L$_{xy}$ / (closest) $Z_d$ L$_{xy}$"),
                   lambda objs, mask: objs["egm_ljs"].kinvtx.lxy
                       / lxy(objs["egm_ljs"].nearest(objs["genAs"], threshold=0.4))),
        ],
    ),
    # LJ Res vs Reco Lxy
    "mu_lj_genA_ptRatio_vs_recolxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="mu_lj_genA_ptRatio"),
                   lambda objs, mask: objs["mu_ljs"].pt
                       / objs["mu_ljs"].nearest(objs["genAs"]).pt),
            h.Axis(hist.axis.Regular(100, 0, 300, name="mu_lj_recolxy"),
                   lambda objs, mask: objs["mu_ljs"].kinvtx.lxy),
        ],
    ),
    "egm_lj_genA_ptRatio_vs_recolxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="egm_lj_genA_ptRatio"),
                   lambda objs, mask: objs["egm_ljs"].pt
                       / objs["egm_ljs"].nearest(objs["genAs"]).pt),
            h.Axis(hist.axis.Regular(100, 0, 300, name="egm_lj_recolxy"),
                   lambda objs, mask: objs["egm_ljs"].kinvtx.lxy),
        ],
    ),
    # LJ Res vs True Lxy, 0.4 thresholds on dR matching
    "egm_lj_genA_ptRatio_vs_truelxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="egm_lj_genA_ptRatio"),
                   lambda objs, mask: objs["egm_ljs"].pt
                       / objs["egm_ljs"].nearest(objs["genAs"], threshold=0.4).pt),
            h.Axis(hist.axis.Regular(100, 0, 300, name="egm_lj_truelxy"),
                   lambda objs, mask: lxy(objs["egm_ljs"].nearest(objs["genAs"], threshold=0.4))),
        ],
    ),
    "mu_lj_genA_ptRatio_vs_truelxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 2.0, name="mu_lj_genA_ptRatio"),
                   lambda objs, mask: objs["mu_ljs"].pt
                       / objs["mu_ljs"].nearest(objs["genAs"], threshold=0.4).pt),
            h.Axis(hist.axis.Regular(100, 0, 300, name="mu_lj_truelxy"),
                   lambda objs, mask: lxy(objs["mu_ljs"].nearest(objs["genAs"], threshold=0.4))),
        ],
    ),
    "dsaMuon0_genMu0_ptRatio_vs_truelxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0., 2.0, name="dsaMuon0_genMu0_ptRatio"),
                   lambda objs, mask: (objs["dsaMuons"][mask,0:1].pt
                       / objs["dsaMuons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(100, 0, 300, name="dsaMuon0_lj_truelxy"),
                   lambda objs, mask: lxy(objs["dsaMuons"][mask,0:1].nearest(objs["genAs"][mask], threshold=0.4))),
        ],
        evt_mask=lambda objs: ((ak.num(matched(objs["genMus"], objs["dsaMuons"], 0.4)) > 0)
                               & (ak.num(matched(objs["genAs"], objs["dsaMuons"], 0.4)) > 0)),
    ),
    "muon0_genMu0_ptRatio_vs_truelxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0., 2.0, name="muon0_genMu0_ptRatio"),
                   lambda objs, mask: (objs["muons"][mask,0:1].pt
                       / objs["muons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(100, 0, 300, name="pfMuon0_lj_truelxy"),
                   lambda objs, mask: lxy(objs["muons"][mask,0:1].nearest(objs["genAs"][mask], threshold=0.4))),
        ],
        evt_mask=lambda objs: ((ak.num(matched(objs["genMus"], objs["muons"], 0.4)) > 0)
                               & (ak.num(matched(objs["genAs"], objs["muons"], 0.4)) > 0)),
    ),
    # LJ Res vs True pT, dR 0.4 matching window
    "dsaMuon0_genMu0_ptRatio_vs_truept": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2.0, name="dsaMuon0_genMu0_ptRatio"),
                   lambda objs, mask: (objs["dsaMuons"][mask,0:1].pt
                       / objs["dsaMuons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(200, 0, 1000, name="genMu0_pt"),
                   lambda objs, mask: (objs["dsaMuons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: (ak.num(objs["dsaMuons"]) > 0),
    ),
    "muon0_genMu0_ptRatio_vs_truept": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2.0, name="muon0_genMu0_ptRatio"),
                   lambda objs, mask: (objs["muons"][mask,0:1].pt
                       / objs["muons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(200, 0, 1000, name="genMu0_pt"),
                   lambda objs, mask: (objs["muons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: (ak.num(objs["muons"]) > 0),
    ),
    "dsaMuon0_muLj_ptRatio_vs_truept": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 2.0, name="dsaMuon0_genMu0_ptRatio"),
                   lambda objs, mask: (objs["dsaMuons"][mask,0:1].nearest(objs["ljs"][mask], threshold=0.4).pt
                       / objs["dsaMuons"][mask,0:1].nearest(objs["genAs"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(200, 0, 1000, name="genMu0_pt"),
                   lambda objs, mask: (objs["dsaMuons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: (ak.num(objs["dsaMuons"]) > 0),
    ),
    "muon0_muLj_ptRatio_vs_truept": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0., 2.0, name="muon0_muLj_ptRatio"),
                   lambda objs, mask: (objs["muons"][mask,0:1].nearest(objs["ljs"][mask], threshold=0.4).pt
                       / objs["muons"][mask,0:1].nearest(objs["genAs"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(200, 0, 1000, name="genMu0_pt"),
                   lambda objs, mask: (objs["muons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
        ],
        evt_mask=lambda objs: ((ak.num(matched(objs["ljs"], objs["muons"], 0.4)) > 0)
                               & (ak.num(matched(objs["genMus"], objs["muons"], 0.4)) > 0)),
    ),
    "egmLj_ptRatio_vs_egm_truept": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0., 2.0, name="egm_lj_genA_ptRatio"),
                   lambda objs, mask: objs["egm_ljs"].pt
                       / objs["egm_ljs"].nearest(objs["genAs"], threshold=0.4).pt),
            h.Axis(hist.axis.Regular(100, 0, 1000, name="genE_pt"),
                   lambda objs, mask: (objs["egm_ljs"].nearest(objs["genEs"], threshold=0.4).pt)[mask,0]),
        ],
    ),
    # LJ True pT vs True Lxy, dR 0.4 matching window
    "genMu0_truept_vs_dsaMuon0_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 1000, name="genMu0_pt"),
                   lambda objs, mask: (objs["dsaMuons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(100, 0, 300, name="dsaMuon0_lj_truelxy"),
                   lambda objs, mask: lxy(objs["dsaMuons"][mask,0:1].nearest(objs["genAs"][mask], threshold=0.4))),
        ],
        evt_mask=lambda objs: ((ak.num(matched(objs["genMus"], objs["dsaMuons"], 0.4)) > 0)
                               & (ak.num(matched(objs["genAs"], objs["dsaMuons"], 0.4)) > 0)),
    ),
    "genMu0_truept_vs_muon0_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 1000, name="genMu0_pt"),
                   lambda objs, mask: (objs["muons"][mask,0:1].nearest(objs["genMus"][mask], threshold=0.4).pt)),
            h.Axis(hist.axis.Regular(100, 0, 300, name="pfMuon0_lj_truelxy"),
                   lambda objs, mask: lxy(objs["muons"][mask,0:1].nearest(objs["genAs"][mask], threshold=0.4))),
        ],
        evt_mask=lambda objs: ((ak.num(matched(objs["genMus"], objs["muons"], 0.4)) > 0)
                               & (ak.num(matched(objs["genAs"], objs["muons"], 0.4)) > 0)),
    ),
    # Bound State Kinematics
    "genBS_n": h.Histogram([
                               h.Axis(hist.axis.Integer(0, 10, name=r"Num BS to $Z_d$"),
                                      lambda objs, mask: ak.num(derived_objs["genBSs_toA"](objs).pt)
                                     ),
                           ],
    ),
    "genBS_pt": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 1000, name="genBSs_toA_pt", label=r"Gen BS (to $Z_d$) $p_T$ (GeV)"),
               lambda objs, mask: derived_objs["genBSs_toA"](objs).pt),
    ]),
    "genBS_eta": h.Histogram([
        h.Axis(hist.axis.Regular(50, -10, 10, name="genBSs_toA_eta", label=r"Gen BS (to $Z_d$) $\eta$"),
               lambda objs, mask: derived_objs["genBSs_toA"](objs).eta),
    ]),
    "genBS_phi": h.Histogram([
        h.Axis(hist.axis.Regular(50, -math.pi, math.pi, name="genBSs_toA_phi", label=r"Gen BS (to $Z_d$) $\phi$"),
               lambda objs, mask: derived_objs["genBSs_toA"](objs).phi),
    ]),
    "genBS_mass": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 1200, name="genBSs_toA_mass", label=r"Gen BS (to $Z_d$) Mass (GeV)"),
               lambda objs, mask: derived_objs["genBSs_toA"](objs).mass),
    ]),
    "genBS_from_genAs_pt": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 1000, name="genBS_from_genAs_pt", label=r"BS (reco from Gen $Z_d$) $p_T$ (GeV)"),
               lambda objs, mask: derived_objs["genBS_from_genAs"](objs).pt),
    ]),
    "genBS_from_genAs_eta": h.Histogram([
        h.Axis(hist.axis.Regular(50, -10, 10, name="genBS_from_genAs_eta", label=r"BS (reco from Gen $Z_d$) $\eta$"),
               lambda objs, mask: derived_objs["genBS_from_genAs"](objs).eta),
    ]),
    "genBS_from_genAs_phi": h.Histogram([
        h.Axis(hist.axis.Regular(50, -math.pi, math.pi, name="genBS_from_genAs_phi", label=r"BS (reco from Gen $Z_d$) $\phi$"),
               lambda objs, mask: derived_objs["genBS_from_genAs"](objs).phi),
    ]),
    "genBS_from_genAs_mass": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 1200, name="genBS_from_genAs_mass", label=r"BS (reco from Gen $Z_d$) Mass (GeV)"),
               lambda objs, mask: derived_objs["genBS_from_genAs"](objs).mass),
    ]),
    # Dark Photon Kinematics
    "genA_n": h.Histogram([
                               h.Axis(hist.axis.Integer(0, 10, name=r"Num $Z_d$"),
                                      lambda objs, mask: ak.num(objs["genAs"].pt)
                                     ),
                           ],
    ),
    "genAs_mass":  obj_attr("genAs", "mass", nbins=100, xmax=10),
    "genAs_eta":   obj_attr("genAs", "eta", nbins=50, xmin=-5, xmax=5),
    "genAs_phi":   obj_attr("genAs", "phi"),
    "genAs_gamma": obj_attr("genAs", "gamma"),
    "genAs_cosTheta_bsFrame": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -1, 1, name="genAs_cosTheta", label=r"$\cos\theta^*$ ($Z_d$ in BS Frame)"),
                   lambda objs, mask: cos_theta_in_parent_frame(objs, mask, "genAs")),
        ],
    ),
    "genAs_cosTheta_centralBS": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, -1, 1, name="genAs_cosTheta", label=r"$\cos\theta^*$ (Central BS)"),
                   lambda objs, mask: cos_theta_in_parent_frame(objs, mask, "genAs")),
        ],
        evt_mask=lambda objs: (ak.num(derived_objs["genBSs_toA"](objs)) > 0) & (abs(derived_objs["genBSs_toA"](objs)[:, 0].eta) < 1.0),
    ),
    "genMus_fromA_n": h.Histogram([
                               h.Axis(hist.axis.Integer(0, 10, name=r"Num Gen $\mu$ (from $Z_d$)"),
                                      lambda objs, mask: ak.num(objs["genMus_fromA"].pt)
                                     ),
                           ],
    ),
    "genEs_fromA_n": h.Histogram([
                               h.Axis(hist.axis.Integer(0, 10, name=r"Num Gen $e$ (from $Z_d$)"),
                                      lambda objs, mask: ak.num(objs["genEs_fromA"].pt)
                                     ),
                           ],
    ),
    "genA_from_genMus_mass": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 10, name="genA_from_genMus_mass", label=r"genA_from_genMus Mass (GeV)"),
               lambda objs, mask: derived_objs["genA_from_genMus"](objs).mass),
    ]),
    "genA_from_genMus_eta": h.Histogram([
        h.Axis(hist.axis.Regular(50, -5, 5, name="genA_from_genMus_eta", label=r"genA_from_genMus $\eta$"),
               lambda objs, mask: derived_objs["genA_from_genMus"](objs).eta),
    ]),
    "genA_from_genMus_phi": h.Histogram([
        h.Axis(hist.axis.Regular(50, -math.pi, math.pi, name="genA_from_genMus_phi", label=r"genA_from_genMus $\phi$"),
               lambda objs, mask: derived_objs["genA_from_genMus"](objs).phi),
    ]),
    "genA_from_genMus_pt": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 1000, name="genA_from_genMus_pt", label=r"genA_from_genMus $p_T$ (GeV)"),
               lambda objs, mask: derived_objs["genA_from_genMus"](objs).pt),
    ]),
    "genA_from_genEs_mass": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 10, name="genA_from_genEs_mass", label=r"genA_from_genEs Mass (GeV)"),
               lambda objs, mask: derived_objs["genA_from_genEs"](objs).mass),
    ]),
    "genA_from_genEs_eta": h.Histogram([
        h.Axis(hist.axis.Regular(50, -5, 5, name="genA_from_genEs_eta", label=r"genA_from_genEs $\eta$"),
               lambda objs, mask: derived_objs["genA_from_genEs"](objs).eta),
    ]),
    "genA_from_genEs_phi": h.Histogram([
        h.Axis(hist.axis.Regular(50, -math.pi, math.pi, name="genA_from_genEs_phi", label=r"genA_from_genEs $\phi$"),
               lambda objs, mask: derived_objs["genA_from_genEs"](objs).phi),
    ]),
    "genA_from_genEs_pt": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 1000, name="genA_from_genEs_pt", label=r"genA_from_genEs $p_T$ (GeV)"),
               lambda objs, mask: derived_objs["genA_from_genEs"](objs).pt),
    ]),
    # Lepton Kinematics
    "genMus_status":         obj_attr("genMus", "status"),
    "genEs_status":          obj_attr("genEs", "status"),
    "genMus_fromA_status":   obj_attr("genMus_fromA", "status"),
    "genEs_fromA_status":    obj_attr("genEs_fromA", "status"),
    "genMus_fromA_eta":      obj_attr("genMus_fromA", "eta"),
    "genEs_fromA_eta":       obj_attr("genEs_fromA", "eta"),
    "genMus_fromA_pt":       obj_attr("genMus_fromA", "pt"),
    "genEs_fromA_pt":        obj_attr("genEs_fromA", "pt"),
    "genMus_fromA_dxy":            obj_attr("genMus_fromA", "dxy", absval=True, xmax=10, nbins=100),
    "genMus_fromA_dxy_lowRange":   obj_attr("genMus_fromA", "dxy", absval=True, xmax=1, nbins=100),
    "genMus_fromA_dxy_XLowRange":  obj_attr("genMus_fromA", "dxy", absval=True, xmax=0.1, nbins=100),
    "genMus_fromA_dxy_XXLowRange": obj_attr("genMus_fromA", "dxy", absval=True, xmax=0.01, nbins=100),
    "genEs_fromA_dxy":             obj_attr("genEs_fromA", "dxy", absval=True, xmax=10, nbins=100),
    "genEs_fromA_dxy_lowRange":    obj_attr("genEs_fromA", "dxy", absval=True, xmax=1, nbins=100),
    "genEs_fromA_dxy_XLowRange":   obj_attr("genEs_fromA", "dxy", absval=True, xmax=0.1, nbins=100),
    "genEs_fromA_dxy_XXLowRange":  obj_attr("genEs_fromA", "dxy", absval=True, xmax=0.01, nbins=100),
    "genMu_AFrame_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 3, name="genMu_AFrame_pt",
                                     label=r"Gen $\mu$ $p_T$ in $Z_d$ Frame [GeV]"),
                   lambda objs, mask: pt_in_parent_frame(objs, mask, "genMus_fromA", mass=0.105658)),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus_fromA"]) > 0,
    ),
    "genE_AFrame_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 3, name="genE_AFrame_pt",
                                     label=r"Gen $e$ $p_T$ in $Z_d$ Frame [GeV]"),
                   lambda objs, mask: pt_in_parent_frame(objs, mask, "genEs_fromA", mass=0.000511)),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs_fromA"]) > 0,
    ),
    "genMu0_AFrame_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 3, name="genMu0_AFrame_pt", label=r"Gen $\mu$ $p_T$ ($Z_d$ Frame)"),
                   lambda objs, mask: pt_sorted_in_parent_frame(objs, mask, "genMus_fromA", 0, mass=0.105658)),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus_fromA"]) > 0,
    ),
    "genMu1_AFrame_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 3, name="genMu1_AFrame_pt", label=r"Gen $\mu$ $p_T$ ($Z_d$ Frame)"),
                   lambda objs, mask: pt_sorted_in_parent_frame(objs, mask, "genMus_fromA", 1, mass=0.105658)),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus_fromA"]) > 1,
    ),
    "genE0_AFrame_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 3, name="genE0_AFrame_pt", label=r"Gen $e$ $p_T$ ($Z_d$ Frame)"),
                   lambda objs, mask: pt_sorted_in_parent_frame(objs, mask, "genEs_fromA", 0, mass=0.000511)),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs_fromA"]) > 0,
    ),
    "genE1_AFrame_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 3, name="genE1_AFrame_pt", label=r"Gen $e$ $p_T$ ($Z_d$ Frame)"),
                   lambda objs, mask: pt_sorted_in_parent_frame(objs, mask, "genEs_fromA", 1, mass=0.000511)),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs_fromA"]) > 1,
    ),
    "genMu_AFrame_absCosTheta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"Gen $\mu$ $|\cos\theta^*|$ (in $Z_d$ Frame)"),
                   lambda objs, mask: abs(cos_theta_in_parent_frame(objs, mask, "genMus_fromA", mass=0.105658))),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus_fromA"]) >= 2,
    ),
    "genE_AFrame_absCosTheta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"Gen $e$ $|\cos\theta^*|$ (in $Z_d$ Frame)"),
                   lambda objs, mask: abs(cos_theta_in_parent_frame(objs, mask, "genEs_fromA", mass=0.000511))),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs_fromA"]) >= 2,
    ),
    "genMu_ptRatio_vs_absCosTheta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="cosTheta", label=r"Gen $\mu$ $|\cos\theta^*|$"),
                   lambda objs, mask: abs(cos_theta_in_parent_frame(objs, mask, "genMus_fromA", mass=0.105658))[:, 0]),

            h.Axis(hist.axis.Regular(50, 0, 1, name="ptRatio", label=r"Lab Frame Ratio $p_T^{sub} / p_T^{lead}$"),
                   lambda objs, mask: lab_pt_ratio(objs, mask, "genMus_fromA")),
        ],
        evt_mask=lambda objs: ak.num(objs["genMus_fromA"]) >= 2,
    ),
    "genE_ptRatio_vs_absCosTheta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(50, 0, 1, name="cosTheta", label=r"Gen $e$ $|\cos\theta^*|$"),
                   lambda objs, mask: abs(cos_theta_in_parent_frame(objs, mask, "genEs_fromA", mass=0.000511))[:, 0]),

            h.Axis(hist.axis.Regular(50, 0, 1, name="ptRatio", label=r"Lab Frame Ratio $p_T^{sub} / p_T^{lead}$"),
                   lambda objs, mask: lab_pt_ratio(objs, mask, "genEs_fromA")),
        ],
        evt_mask=lambda objs: ak.num(objs["genEs_fromA"]) >= 2,
    ),
   "muon_bjet_inv_mass": h.Histogram(
    [
        h.Axis(
            hist.axis.Regular(200, 0, 200, name="muon_bjet_inv_mass",
            label=r"Invariant Mass ($\mu_{0}$, bjet)"),
            lambda objs, mask: ak.fill_none(
                (objs["muons"][mask][:, 0]
                 + objs["muons"][mask][:, 0].nearest(objs["bjets"][mask],
                                                     threshold=0.4)).mass, np.nan),),
    ],
    evt_mask=lambda objs:
        (ak.num(objs["bjets"]) > 0) &
        (ak.num(objs["muons"]) > 0),
),
   "muon_bjet_min_inv_mass": h.Histogram(
    [
        h.Axis(
            hist.axis.Regular(200, 0, 200, name="muon_bjet_min_inv_mass",label=r"min Invariant Mass ($\mu_{0}$, bjet)"),
                 lambda objs, mask: ak.min(
                (objs["muons"][mask][:, 0] + objs["bjets"][mask]).mass, axis=1),),
    ],
    evt_mask=lambda objs: (ak.num(objs["bjets"]) > 0) &(ak.num(objs["muons"]) > 0),
   ),
    "mu_lj_pfN_dsaN": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="mu_lj_pfN",
                                     label=r"mu_lj_pfN"),
                  lambda objs, mask: objs["mu_ljs"].pfMu_n),
            h.Axis(hist.axis.Regular(10, 0, 10, name="mu_lj_dsaN",
                                     label=r" mu_lj_dsaN"),
                  lambda objs, mask: objs["mu_ljs"].dsaMu_n),
        ],
    ),
    "mu_lj_vxSpread_dsa": obj_attr("mu_ljs", "vxSpread_dsa", xmax=100, nbins=200),
    "mu_lj_vySpread_dsa": obj_attr("mu_ljs", "vySpread_dsa", xmax=100, nbins=200),
    "mu_lj_vzSpread_dsa": obj_attr("mu_ljs", "vzSpread_dsa", xmax=100, nbins=200),
    "mu_lj_dxySpread_dsa": obj_attr("mu_ljs", "dxySpread_dsa", xmax=100, nbins=200),
    "mu_lj_dzSpread_dsa": obj_attr("mu_ljs", "dzSpread_dsa", xmax=100, nbins=200),
    "mu_lj_vxySpread_dsa": obj_attr("mu_ljs", "vxySpread_dsa", xmax=100, nbins=200),
    "mu_lj_vyzSpread_dsa": obj_attr("mu_ljs", "vyzSpread_dsa", xmax=100, nbins=200),
    "mu_lj_vzxSpread_dsa": obj_attr("mu_ljs", "vzxSpread_dsa", xmax=100, nbins=200),
    "mu_lj_v3dSpread_dsa": obj_attr("mu_ljs", "v3dSpread_dsa", xmax=100, nbins=200),
    "mu_lj_vxSpread_pf": obj_attr("mu_ljs", "vxSpread_pf", xmax=50, nbins=100),
    "mu_lj_vySpread_pf": obj_attr("mu_ljs", "vySpread_pf", xmax=50, nbins=100),
    "mu_lj_vzSpread_pf": obj_attr("mu_ljs", "vzSpread_pf", xmax=50, nbins=100),
    "mu_lj_dxySpread_pf": obj_attr("mu_ljs", "dxySpread_pf", xmax=50, nbins=100),
    "mu_lj_dzSpread_pf": obj_attr("mu_ljs", "dzSpread_pf", xmax=50, nbins=100),
    "mu_lj_vxySpread_pf": obj_attr("mu_ljs", "vxySpread_pf", xmax=50, nbins=100),
    "mu_lj_vyzSpread_pf": obj_attr("mu_ljs", "vyzSpread_pf", xmax=50, nbins=100),
    "mu_lj_vzxSpread_pf": obj_attr("mu_ljs", "vzxSpread_pf", xmax=50, nbins=100),
    "mu_lj_v3dSpread_pf": obj_attr("mu_ljs", "v3dSpread_pf", xmax=50, nbins=100),
    "mu_lj_vtx_chi2": obj_attr("mu_ljs", "vtx_chi2", nbins=52, xmin=-2, xmax=50),  # xmin=-2 keeps the -1 no-vertex sentinel in its own unit-width bin
    # log-x companion for threshold scans: PatMuonVertex normChi2 spans ~8
    # decades, so much of the PF-PF population overflows the linear axis. Bin
    # [-1.5, -0.5] holds the -1 no-vertex sentinel; [-0.5, 1e-3) holds ~0 fits
    "mu_lj_vtx_chi2_log": h.Histogram(
        [
            h.Axis(hist.axis.Variable([-1.5, -0.5] + list(np.logspace(-3, 8, 45)),
                                      name="mu_lj_vtx_chi2_log",
                                      label="mu-type LJ best dimuon-vertex normChi2"),
                   lambda objs, mask: objs["mu_ljs"].vtx_chi2),
        ],
    ),
    "egm_lj_dxySpread_ele": obj_attr("egm_ljs", "dxySpread_ele", xmax=100, nbins=200),
    "egm_lj_dzSpread_ele": obj_attr("egm_ljs", "dzSpread_ele", xmax=100, nbins=200),
    "mu_lj_vxSpread_mu": obj_attr("mu_ljs", "vxSpread_mu", xmax=100, nbins=200),
    "mu_lj_vySpread_mu": obj_attr("mu_ljs", "vySpread_mu", xmax=100, nbins=200),
    "mu_lj_vzSpread_mu": obj_attr("mu_ljs", "vzSpread_mu", xmax=100, nbins=200),
    "mu_lj_dxySpread_mu": obj_attr("mu_ljs", "dxySpread_mu", xmax=100, nbins=200),
    "mu_lj_dzSpread_mu": obj_attr("mu_ljs", "dzSpread_mu", xmax=100, nbins=200),
    "mu_lj_vxySpread_mu": obj_attr("mu_ljs", "vxySpread_mu", xmax=100, nbins=200),
    "mu_lj_vyzSpread_mu": obj_attr("mu_ljs", "vyzSpread_mu", xmax=100, nbins=200),
    "mu_lj_vzxSpread_mu": obj_attr("mu_ljs", "vzxSpread_mu", xmax=100, nbins=200),
    "mu_lj_v3dSpread_mu": obj_attr("mu_ljs", "v3dSpread_mu", xmax=100, nbins=200),
    # pT-sliced DSA-muon distributions for the cosmic-tail check: cosmics pile up at
    # phi ~ +-pi/2, have large |dxy| and large pT uncertainty; collision muons do not
    "mu_lj_dsaMuon_pt_phi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 500, name="mu_lj_dsaMuon_pt", label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Regular(16, -math.pi, math.pi, name="mu_lj_dsaMuon_phi", label=r"DSA $\mu$ $\phi$"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.phi),
        ],
    ),
    "mu_lj_dsaMuon_pt_absdxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 500, name="mu_lj_dsaMuon_pt", label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Regular(40, 0, 100, name="mu_lj_dsaMuon_absdxy", label=r"DSA $\mu$ |dxy| (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dxy)),
        ],
    ),
    "mu_lj_dsaMuon_pt_relPtErr": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 500, name="mu_lj_dsaMuon_pt", label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Regular(40, 0, 2, name="mu_lj_dsaMuon_relPtErr", label=r"DSA $\mu$ $\sigma(p_T)/p_T$"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.ptErr / objs["mu_ljs"].dsaMuons.pt),
        ],
    ),
    "mu_lj_dsaMuon_pt_abseta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 500, name="mu_lj_dsaMuon_pt", label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Regular(24, 0, 2.4, name="mu_lj_dsaMuon_abseta", label=r"DSA $\mu$ $|\eta|$"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.eta)),
        ],
    ),
    # muon-system hit count: a cosmic crosses the whole detector and leaves hits in many
    # chambers, while a mismeasured collision muon typically leaves few
    "mu_lj_dsaMuon_pt_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Regular(25, 0, 500, name="mu_lj_dsaMuon_pt", label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Regular(12, 0, 60, name="mu_lj_dsaMuon_nHits", label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (objs["mu_ljs"].dsaMuons.trkNumDTHits
                                       + objs["mu_ljs"].dsaMuons.trkNumCSCHits)),
        ],
    ),
    # Coarse pT x (phi | |eta|) x nHits cubes: the cosmic excess sits at phi ~ +-pi/2 and
    # at high hit multiplicity, so the nHits axis separates the cosmic and collision
    # populations inside the same pT-phi / pT-|eta| map instead of across two figures
    "mu_lj_dsaMuon_pt_phi_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="mu_lj_dsaMuon_pt",
                                      label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Regular(16, -math.pi, math.pi, name="mu_lj_dsaMuon_phi",
                                     label=r"DSA $\mu$ $\phi$"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.phi),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="mu_lj_dsaMuon_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (objs["mu_ljs"].dsaMuons.trkNumDTHits
                                       + objs["mu_ljs"].dsaMuons.trkNumCSCHits)),
        ],
    ),
    "mu_lj_dsaMuon_pt_abseta_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="mu_lj_dsaMuon_pt",
                                      label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Variable([0, 0.9, 1.2, 2.4], name="mu_lj_dsaMuon_abseta",
                                      label=r"DSA $\mu$ $|\eta|$"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.eta)),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="mu_lj_dsaMuon_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (objs["mu_ljs"].dsaMuons.trkNumDTHits
                                       + objs["mu_ljs"].dsaMuons.trkNumCSCHits)),
        ],
    ),
    # DSA muons that DO have a PF-muon partner: the population the LJ-source cross-cleaning
    # discards. pT(DSA)/pT(PF) compares the vertex-unconstrained standalone momentum with the
    # tracker-constrained momentum of the same muon, so it measures the standalone pT scale
    # and the size of its mismeasurement tail.
    "dsaPfMatch_ptPf_ptDsa": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaPfMatch_ptPf", label=r"Matched PF $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa(objs)[1]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaPfMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa(objs)[0].pt),
        ],
    ),
    "dsaPfMatch_response_relPtErr": h.Histogram(
        [
            h.Axis(hist.axis.Variable(np.logspace(-1, 2, 41), name="dsaPfMatch_response",
                                      label=r"DSA $\mu$ $p_T$ / PF $\mu$ $p_T$"),
                   lambda objs, mask: dsa_pf_response(objs)),
            h.Axis(hist.axis.Regular(20, 0, 2, name="dsaPfMatch_relPtErr",
                                     label=r"DSA $\mu$ $\sigma(p_T)/p_T$"),
                   lambda objs, mask: matched_dsa(objs)[0].ptErr / matched_dsa(objs)[0].pt),
        ],
    ),
    "dsaPfMatch_response_abseta": h.Histogram(
        [
            h.Axis(hist.axis.Variable(np.logspace(-1, 2, 41), name="dsaPfMatch_response",
                                      label=r"DSA $\mu$ $p_T$ / PF $\mu$ $p_T$"),
                   lambda objs, mask: dsa_pf_response(objs)),
            h.Axis(hist.axis.Regular(24, 0, 2.4, name="dsaPfMatch_abseta",
                                     label=r"DSA $\mu$ $|\eta|$"),
                   lambda objs, mask: abs(matched_dsa(objs)[0].eta)),
        ],
    ),
    "dsaPfMatch_response_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable(np.logspace(-1, 2, 41), name="dsaPfMatch_response",
                                      label=r"DSA $\mu$ $p_T$ / PF $\mu$ $p_T$"),
                   lambda objs, mask: dsa_pf_response(objs)),
            h.Axis(hist.axis.Regular(12, 0, 60, name="dsaPfMatch_nHits",
                                     label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (matched_dsa(objs)[0].trkNumDTHits
                                       + matched_dsa(objs)[0].trkNumCSCHits)),
        ],
    ),
    # Full pT(PF) x pT(DSA) migration matrix, sliced in the two quantities the standalone
    # pT resolution depends on: |eta| (barrel / overlap / endcap) and the number of
    # muon-system hits available to the standalone fit. Same pT binning as
    # dsaPfMatch_ptPf_ptDsa, so that hist is the projection of these over the third axis.
    "dsaPfMatch_ptPf_ptDsa_abseta": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaPfMatch_ptPf", label=r"Matched PF $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa(objs)[1]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaPfMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa(objs)[0].pt),
            h.Axis(hist.axis.Variable([0, 0.9, 1.2, 2.4], name="dsaPfMatch_abseta",
                                      label=r"DSA $\mu$ $|\eta|$"),
                   lambda objs, mask: abs(matched_dsa(objs)[0].eta)),
        ],
    ),
    "dsaPfMatch_ptPf_ptDsa_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaPfMatch_ptPf", label=r"Matched PF $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa(objs)[1]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaPfMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa(objs)[0].pt),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="dsaPfMatch_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (matched_dsa(objs)[0].trkNumDTHits
                                       + matched_dsa(objs)[0].trkNumCSCHits)),
        ],
    ),
    # ------------------------------------------------------------------------------------
    # Segment-matched DSA control sample. Mirrors the dsaPfMatch_* set axis for axis, but the
    # PF partner is the one the cross-cleaning itself matched (shared muon-system segments)
    # rather than the nearest PF muon in dR, so the control muons are exactly the population
    # the LJ-source selection discards.
    "dsaSegMatch_ptPf_ptDsa": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptPf",
                                      label=r"Segment-matched PF $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[1]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].pt),
        ],
    ),
    "dsaSegMatch_ptPf_ptDsa_abseta": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptPf",
                                      label=r"Segment-matched PF $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[1]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].pt),
            h.Axis(hist.axis.Variable([0, 0.9, 1.2, 2.4], name="dsaSegMatch_abseta",
                                      label=r"DSA $\mu$ $|\eta|$"),
                   lambda objs, mask: abs(matched_dsa_seg(objs)[0].eta)),
        ],
    ),
    "dsaSegMatch_ptPf_ptDsa_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptPf",
                                      label=r"Segment-matched PF $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[1]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].pt),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="dsaSegMatch_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (matched_dsa_seg(objs)[0].trkNumDTHits
                                       + matched_dsa_seg(objs)[0].trkNumCSCHits)),
        ],
    ),
    "dsaSegMatch_response_abseta": h.Histogram(
        [
            h.Axis(hist.axis.Variable(np.logspace(-1, 2, 41), name="dsaSegMatch_response",
                                      label=r"$p_T$(DSA) / $p_T$(PF)"),
                   lambda objs, mask: dsa_seg_response(objs)),
            h.Axis(hist.axis.Regular(24, 0, 2.4, name="dsaSegMatch_abseta",
                                     label=r"DSA $\mu$ $|\eta|$"),
                   lambda objs, mask: abs(matched_dsa_seg(objs)[0].eta)),
        ],
    ),
    "dsaSegMatch_response_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable(np.logspace(-1, 2, 41), name="dsaSegMatch_response",
                                      label=r"$p_T$(DSA) / $p_T$(PF)"),
                   lambda objs, mask: dsa_seg_response(objs)),
            h.Axis(hist.axis.Regular(12, 0, 60, name="dsaSegMatch_nHits",
                                     label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (matched_dsa_seg(objs)[0].trkNumDTHits
                                       + matched_dsa_seg(objs)[0].trkNumCSCHits)),
        ],
    ),
    # Same axes as dsaPfMatch_response_relPtErr, so the fake-match exposure test
    # P(relPtErr < 0.3 | response > 2) can be repeated on the segment-matched control sample and
    # compared directly with the dR-matched one it is meant to replace.
    "dsaSegMatch_response_relPtErr": h.Histogram(
        [
            h.Axis(hist.axis.Variable(np.logspace(-1, 2, 41), name="dsaSegMatch_response",
                                      label=r"$p_T$(DSA) / $p_T$(PF)"),
                   lambda objs, mask: dsa_seg_response(objs)),
            h.Axis(hist.axis.Regular(20, 0, 2, name="dsaSegMatch_relPtErr",
                                     label=r"DSA $\mu$ $\sigma(p_T)/p_T$"),
                   lambda objs, mask: (matched_dsa_seg(objs)[0].ptErr
                                       / matched_dsa_seg(objs)[0].pt)),
        ],
    ),
    # The cross-cleaning is an existential condition -- one qualifying PF partner removes the
    # DSA track -- so when several qualify it names none of them and the pT that goes in the
    # denominator is a choice. These two histograms make that choice measurable instead of
    # assumed: the multiplicity axis isolates the ambiguous muons, and the second matrix repeats
    # the migration with the opposite extreme (fewest shared segments) so the fold can be run
    # both ways and the spread quoted.
    "dsaSegMatch_ptPf_ptDsa_nPartners": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptPf",
                                      label=r"Segment-matched PF $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[1]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].pt),
            h.Axis(hist.axis.Regular(5, 0.5, 5.5, name="dsaSegMatch_nPartners",
                                     label=r"N(PF partners that remove the DSA track)"),
                   lambda objs, mask: matched_dsa_seg(objs)[2]),
        ],
    ),
    "dsaSegMatch_ptPfFewest_ptDsa": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptPfFewest",
                                      label=r"Fewest-segment PF partner $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[3]),
            h.Axis(hist.axis.Variable([0, 10, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500],
                                      name="dsaSegMatch_ptDsa", label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].pt),
        ],
    ),
    # The two halo-sensitive variables on the control muons, binned exactly as they are for the
    # LJ DSA muons below, so the two populations can be compared bin for bin.
    "dsaSegMatch_ptDsa_absdxyBS_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="dsaSegMatch_ptDsa",
                                      label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].pt),
            h.Axis(hist.axis.Variable([0, 0.1, 0.5, 2, 10, 50, 200], name="dsaSegMatch_absdxyBS",
                                      label=r"DSA $\mu$ |dxy| to beamspot (cm)"),
                   lambda objs, mask: abs(matched_dsa_seg(objs)[0].dxyBS)),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="dsaSegMatch_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (matched_dsa_seg(objs)[0].trkNumDTHits
                                       + matched_dsa_seg(objs)[0].trkNumCSCHits)),
        ],
    ),
    "dsaSegMatch_ptDsa_nDTHits_nHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="dsaSegMatch_ptDsa",
                                      label=r"DSA $\mu$ $p_T$ (GeV)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].pt),
            h.Axis(hist.axis.Variable([0, 1, 6, 12, 24, 60], name="dsaSegMatch_nDTHits",
                                      label=r"DSA $\mu$ N(DT hits)"),
                   lambda objs, mask: matched_dsa_seg(objs)[0].trkNumDTHits),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="dsaSegMatch_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (matched_dsa_seg(objs)[0].trkNumDTHits
                                       + matched_dsa_seg(objs)[0].trkNumCSCHits)),
        ],
    ),
    # ------------------------------------------------------------------------------------
    # Beam-halo diagnostics for the mu-LJ DSA muons. Halo muons travel parallel to the beam,
    # so they are displaced from the beamspot, sit in the endcap, cross CSCs but few or no DTs,
    # and pile up at horizontal phi. The first axis pair (pT, nHits) is common to all three so
    # each can be read in the same >= 200 GeV, low-hit corner where the excess sits.
    "mu_lj_dsaMuon_pt_nHits_absdxyBS": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="mu_lj_dsaMuon_pt",
                                      label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="mu_lj_dsaMuon_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (objs["mu_ljs"].dsaMuons.trkNumDTHits
                                       + objs["mu_ljs"].dsaMuons.trkNumCSCHits)),
            h.Axis(hist.axis.Variable([0, 0.1, 0.5, 2, 10, 50, 200], name="mu_lj_dsaMuon_absdxyBS",
                                      label=r"DSA $\mu$ |dxy| to beamspot (cm)"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.dxyBS)),
        ],
    ),
    # trkNumDTHits bin 0 ([0, 1)) is the CSC-only population: beam halo leaves no DT hits.
    "mu_lj_dsaMuon_pt_nHits_nDTHits": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="mu_lj_dsaMuon_pt",
                                      label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Variable([0, 20, 30, 60], name="mu_lj_dsaMuon_nHits",
                                      label=r"DSA $\mu$ N(DT + CSC hits)"),
                   lambda objs, mask: (objs["mu_ljs"].dsaMuons.trkNumDTHits
                                       + objs["mu_ljs"].dsaMuons.trkNumCSCHits)),
            h.Axis(hist.axis.Variable([0, 1, 6, 12, 24, 60], name="mu_lj_dsaMuon_nDTHits",
                                      label=r"DSA $\mu$ N(DT hits)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.trkNumDTHits),
        ],
    ),
    "mu_lj_dsaMuon_pt_phi_abseta": h.Histogram(
        [
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="mu_lj_dsaMuon_pt",
                                      label=r"$\mu$- type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.pt),
            h.Axis(hist.axis.Regular(16, -math.pi, math.pi, name="mu_lj_dsaMuon_phi",
                                     label=r"DSA $\mu$ $\phi$"),
                   lambda objs, mask: objs["mu_ljs"].dsaMuons.phi),
            h.Axis(hist.axis.Variable([0, 0.9, 1.2, 2.4], name="mu_lj_dsaMuon_abseta",
                                      label=r"DSA $\mu$ $|\eta|$"),
                   lambda objs, mask: abs(objs["mu_ljs"].dsaMuons.eta)),
        ],
    ),
    # Failed-MET-filter bit mask (0 = all ten filters of "pass flags" passed), against the
    # highest mu-LJ DSA muon pT of the event (underflow: no DSA muon in a mu-type LJ), with the
    # pT edges of the halo diagnostics above. Meant for channels without "pass flags".
    "met_filter_fail_mask": h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 1 << len(MET_FILTERS), name="met_filter_fail_mask",
                                     label="Failed MET filter bit mask"),
                   lambda objs, mask: met_filter_fail_mask(objs)),
            h.Axis(hist.axis.Variable([0, 100, 200, 500], name="mu_lj_dsaMuon_max_pt",
                                      label=r"Highest $\mu$-type LJ DSA $\mu$ pT (GeV)"),
                   lambda objs, mask: mu_lj_dsa_max_pt(objs)),
        ],
    ),
    # ------------------------------------------------------------------------------------
    # Vertex outcome of every mu-type LJ against the gen dark photon's Lxy and the LJ's muon-pair
    # opening angle. vtx_chi2 bin [-1.5, -0.5) is the -1 no-vertex sentinel, [0, 5) passes the
    # vertex requirement, >= 5 (overflow included) fails it. The muon count is an axis rather
    # than a mask, so the vtx_chi2 marginal equals mu_lj_vtx_chi2's.
    "mu_lj_vtxChi2_muonN_genA_lxy": h.Histogram(
        [
            h.Axis(hist.axis.Variable([-1.5, -0.5, 0, 1, 2, 5, 10, 100, 1e4, 1e9],
                                      name="vtx_chi2",
                                      label="mu-type LJ best dimuon-vertex normChi2"),
                   lambda objs, mask: objs["mu_ljs"].vtx_chi2),
            h.Axis(hist.axis.Variable([1, 2, 3, 11], name="mu_lj_muonN",
                                      label=r"N($\mu$) in $\mu$-type LJ (PF + DSA)"),
                   lambda objs, mask: mu_lj_muon_count(objs)),
            h.Axis(hist.axis.Variable([0, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000],
                                      name="genA_lxy",
                                      label=r"$L_{xy}$ of the matched $Z_d\rightarrow\mu\mu$ (cm)"),
                   lambda objs, mask: mu_lj_gen_a_lxy(objs)),
        ],
    ),
    "mu_lj_vtxChi2_muonN_mumu_dR": h.Histogram(
        [
            h.Axis(hist.axis.Variable([-1.5, -0.5, 0, 1, 2, 5, 10, 100, 1e4, 1e9],
                                      name="vtx_chi2",
                                      label="mu-type LJ best dimuon-vertex normChi2"),
                   lambda objs, mask: objs["mu_ljs"].vtx_chi2),
            h.Axis(hist.axis.Variable([1, 2, 3, 11], name="mu_lj_muonN",
                                      label=r"N($\mu$) in $\mu$-type LJ (PF + DSA)"),
                   lambda objs, mask: mu_lj_muon_count(objs)),
            h.Axis(hist.axis.Variable([0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0],
                                      name="mu_lj_mumu_dR",
                                      label=r"$\Delta R$ of the two leading LJ muons"),
                   lambda objs, mask: mu_lj_mumu_dr(objs)),
        ],
    ),
    "mu_lj_vtxChi2_genA_lxy_mumu_dR": h.Histogram(
        [
            h.Axis(hist.axis.Variable([-1.5, -0.5, 0, 1, 2, 5, 10, 100, 1e4, 1e9],
                                      name="vtx_chi2",
                                      label="mu-type LJ best dimuon-vertex normChi2"),
                   lambda objs, mask: objs["mu_ljs"].vtx_chi2),
            h.Axis(hist.axis.Variable([0, 1, 10, 100, 1000], name="genA_lxy",
                                      label=r"$L_{xy}$ of the matched $Z_d\rightarrow\mu\mu$ (cm)"),
                   lambda objs, mask: mu_lj_gen_a_lxy(objs)),
            h.Axis(hist.axis.Variable([0, 0.02, 0.1, 0.5, 1.0], name="mu_lj_mumu_dR",
                                      label=r"$\Delta R$ of the two leading LJ muons"),
                   lambda objs, mask: mu_lj_mumu_dr(objs)),
        ],
    ),
    # The same outcome against the generated dR of the matched dark photon's two daughter
    # muons, which the reconstructed muon directions mismeasure. An LJ without a matched dark
    # photon fills the underflow of both gen axes, so the vtx_chi2 marginal over the flow bins
    # equals mu_lj_vtx_chi2's and the gen-matched LJs are those with genA_lxy >= 0.
    "mu_lj_vtxChi2_genA_lxy_genMuMu_dR": h.Histogram(
        [
            h.Axis(hist.axis.Variable([-1.5, -0.5, 0, 1, 2, 5, 10, 100, 1e4, 1e9],
                                      name="vtx_chi2",
                                      label="mu-type LJ best dimuon-vertex normChi2"),
                   lambda objs, mask: objs["mu_ljs"].vtx_chi2),
            h.Axis(hist.axis.Variable([0, 1, 10, 100, 1000], name="genA_lxy",
                                      label=r"$L_{xy}$ of the matched $Z_d\rightarrow\mu\mu$ (cm)"),
                   lambda objs, mask: mu_lj_gen_a_lxy(objs)),
            h.Axis(hist.axis.Variable([0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5],
                                      name="genA_mumu_dR",
                                      label=r"Generated $\Delta R$ of the matched $Z_d$'s two muons"),
                   lambda objs, mask: mu_lj_gen_a_mumu_dr(objs)),
        ],
    ),
    # LJ and vertex efficiency against the generated decay. One entry per genAs_toMu with two
    # children: matched (1) or not (0) to a mu-type LJ within dR < 0.4, against its Lxy, its
    # daughters' dR, the softer daughter's pT and whether both daughters have |eta| < 2.4.
    # All entries are the denominator of the LJ and LJ-plus-vertex efficiencies; the matched entries
    # count a mu-type LJ of any muon count (the numerators, LJs with >= 2 muons, are booked by
    # mu_lj_vtxOutcome_muonN_genA_lxy_dR_softPt_acc).
    "genA_toMu_muLjMatch_lxy_dR_softPt_acc": h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 2, underflow=False, overflow=False,
                                     name="matched_mu_lj",
                                     label=r"Matched to a $\mu$-type LJ within $\Delta R < 0.4$"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "matched")),
            h.Axis(hist.axis.Variable([0, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000],
                                      name="genA_lxy", label=r"$Z_d\rightarrow\mu\mu$ $L_{xy}$ (cm)"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "lxy")),
            h.Axis(hist.axis.Variable([0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5],
                                      name="genA_mumu_dR",
                                      label=r"Generated $\Delta R$ of the $Z_d$'s two muons"),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toMu")),
            h.Axis(hist.axis.Variable([0, 10, 20, 50, 100, 200, 500], name="genA_soft_mu_pt",
                                      label=r"Generated pT of the softer $Z_d$ muon (GeV)"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "soft_pt")),
            h.Axis(hist.axis.Integer(0, 2, underflow=False, overflow=False, name="genA_mu_in_acc",
                                     label=r"Both $Z_d$ muons within $|\eta| < 2.4$"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "in_acc")),
        ],
    ),
    # The histogram above with the dark photon's own generated pT and |eta| added, same entries:
    # does the dark photon's boost explain the mass dependence of the matched fraction at fixed
    # daughter dR and softer-daughter pT?
    "genA_toMu_muLjMatch_lxy_dR_softPt_acc_pt_absEta": h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 2, underflow=False, overflow=False,
                                     name="matched_mu_lj",
                                     label=r"Matched to a $\mu$-type LJ within $\Delta R < 0.4$"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "matched")),
            h.Axis(hist.axis.Variable([0, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000],
                                      name="genA_lxy", label=r"$Z_d\rightarrow\mu\mu$ $L_{xy}$ (cm)"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "lxy")),
            h.Axis(hist.axis.Variable([0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5],
                                      name="genA_mumu_dR",
                                      label=r"Generated $\Delta R$ of the $Z_d$'s two muons"),
                   lambda objs, mask: daughters_dR(objs, mask, "genAs_toMu")),
            h.Axis(hist.axis.Variable([0, 10, 20, 50, 100, 200, 500], name="genA_soft_mu_pt",
                                      label=r"Generated pT of the softer $Z_d$ muon (GeV)"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "soft_pt")),
            h.Axis(hist.axis.Integer(0, 2, underflow=False, overflow=False, name="genA_mu_in_acc",
                                     label=r"Both $Z_d$ muons within $|\eta| < 2.4$"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "in_acc")),
            h.Axis(hist.axis.Variable([0, 50, 100, 200, 300, 500, 1000], name="genA_pt",
                                      label=r"Generated $Z_d\rightarrow\mu\mu$ pT (GeV)"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "pt")),
            h.Axis(hist.axis.Variable([0, 0.9, 1.2, 2.4], name="genA_abs_eta",
                                      label=r"Generated $Z_d\rightarrow\mu\mu$ $|\eta|$"),
                   lambda objs, mask: gen_a_to_mu_lj_eff_axis(objs, mask, "abs_eta")),
        ],
    ),
    # Children per genAs_toMu, so that dark photons the two histograms above leave out (fewer than
    # two children) are counted.
    "genA_toMu_nChildren": h.Histogram(
        [
            h.Axis(hist.axis.Integer(0, 5, name="genA_toMu_nChildren",
                                     label=r"Children of the $Z_d\rightarrow\mu\mu$"),
                   lambda objs, mask: ak.num(objs["genAs_toMu"][mask].children, axis=2)),
        ],
    ),
    # Vertex outcome of every mu-type LJ against the matched dark photon (nearest genAs_toMu
    # within dR < 0.4): vtx_chi2 bins as the outcomes (underflow: below -1.5; [-1.5, 0): no
    # vertex; [0, 5): pass; overflow: >= 5), the LJ's muon count, and the dark photon's Lxy,
    # daughter dR, softer-daughter pT and acceptance flag. An LJ without a matched dark photon
    # fills the underflow of the Lxy, dR and pT axes and acceptance -1.
    "mu_lj_vtxOutcome_muonN_genA_lxy_dR_softPt_acc": h.Histogram(
        [
            h.Axis(hist.axis.Variable([-1.5, -0.5, 0, 5], name="vtx_chi2",
                                      label="mu-type LJ best dimuon-vertex normChi2"),
                   lambda objs, mask: objs["mu_ljs"].vtx_chi2),
            h.Axis(hist.axis.Variable([1, 2, 3, 11], name="mu_lj_muonN",
                                      label=r"N($\mu$) in $\mu$-type LJ (PF + DSA)"),
                   lambda objs, mask: mu_lj_muon_count(objs)),
            h.Axis(hist.axis.Variable([0, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000],
                                      name="genA_lxy",
                                      label=r"$L_{xy}$ of the matched $Z_d\rightarrow\mu\mu$ (cm)"),
                   lambda objs, mask: mu_lj_gen_a_lxy(objs)),
            h.Axis(hist.axis.Variable([0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5],
                                      name="genA_mumu_dR",
                                      label=r"Generated $\Delta R$ of the matched $Z_d$'s two muons"),
                   lambda objs, mask: mu_lj_gen_a_mumu_dr(objs)),
            h.Axis(hist.axis.Variable([0, 10, 20, 50, 100, 200, 500], name="genA_soft_mu_pt",
                                      label=r"Generated pT of the matched $Z_d$'s softer muon (GeV)"),
                   lambda objs, mask: mu_lj_gen_a_soft_pt(objs)),
            h.Axis(hist.axis.Integer(-1, 2, underflow=False, overflow=False, name="genA_mu_in_acc",
                                     label=r"Both matched $Z_d$ muons within $|\eta| < 2.4$"),
                   lambda objs, mask: mu_lj_gen_a_in_acc(objs)),
        ],
    ),
    "dsaMu_pfMu_dR_closest": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 1, name="dsaMu_pfMu_dR_closest"),
                   lambda objs, mask: dR(objs["dsaMuons"], objs["muons"])),
        ],
    ),
    "dsaMu_pfMu_pt_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, -100, 100, name="dsaMu_pfMu_pt_diff"),
                   lambda objs, mask: objs["dsaMuons"].pt - objs["dsaMuons"].nearest(objs["muons"], threshold=0.1).pt),
        ],
    ),
   "cosAlpha_dsa": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -1, 1, name="cosAlpha_dsa",
                                     label=r"CosAlpha(DSA $\mu$, DSA $\mu$)"),
                   lambda objs, mask: cosAlpha(objs["dsaMuons"])),
        ],
    ),
   "cosAlpha_pf": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -1, 1, name="cosAlpha_pf",
                                     label=r"CosAlpha(PF$\mu$, PF$\mu$)"),
                   lambda objs, mask: cosAlpha(objs["muons"])),
        ],
    ),
   "cosAlpha_mu": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -1, 1, name="cosAlpha_mu",
                                     label=r"CosAlpha($\mu$, $\mu$)"),
                   lambda objs, mask: cosAlpha(objs["allMuons"])),
        ],
    ),
   "min_cosAlpha_mu": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -1, 1, name="min_cosAlpha_mu",
                                     label=r"Min CosAlpha($\mu$, $\mu$)"),
                   lambda objs, mask: ak.min(cosAlpha(objs["allMuons"]), axis=1)),
        ],
    ),
   "min_cosAlpha_pf": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -1, 1, name="min_cosAlpha_pf",
                                     label=r"Min CosAlpha(PF $\mu$, PF $\mu$)"),
                   lambda objs, mask: ak.min(cosAlpha(objs["dsaMuons"]), axis=1)),
        ],
    ),
   "min_cosAlpha_dsa": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -1, 1, name="min_cosAlpha_dsa",
                                     label=r"Min CosAlpha(DSA $\mu$, DSA $\mu$)"),
                   lambda objs, mask: ak.min(cosAlpha(objs["muons"]), axis=1)),
        ],
    ),
    "muon_innerVz":obj_attr("muons", "innerVz"),
    "muon_innerVy":obj_attr("muons", "innerVy"),
    "muon_innerVx":obj_attr("muons", "innerVx"),
    "muon_dz_innerVz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 30, name="muon_dz",
                                     label="muon_dz"),
                  lambda objs, mask:objs["muons"].dz),
            h.Axis(hist.axis.Regular(100, 0, 30, name="muon_innerVz",
                                     label="muon_innerVz"),
                  lambda objs, mask: objs["muons"].innerVz),
        ],
    ),
    "mu_lj_dzVzdiff_pf": obj_attr("mu_ljs", "dzVzdiff_pf", xmax=50, nbins=300),
    "muon_dz_innerVz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name="muon_dz_innerVz_diff",
                                     label="muon_dz_innerVz_diff"),
                  lambda objs, mask:abs(objs["muons"].dz - objs["muons"].innerVz)),
        ],
    ),
    "muon_Vz_PVz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name="muon_dz_innerVz_diff",
                                     label="muon_dz_innerVz_diff"),
                  lambda objs, mask:abs(objs["muons"].innerVz - objs["pvs"][:, 0].z)),
        ],
    ),
    "muon_dxy_by_dxyErr": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name="muon_dxy_by_dxyErr",
                                     label=r"PF $\mu$ $d_{xy}/\sigma(d_{xy})$"),
                  lambda objs, mask:abs(objs["muons"].dxy/objs["muons"].dxyErr)),
        ],
    ),
    "muon_dz_by_dzErr": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 50, name="muon_dz_by_dzErr",
                                     label=r"PF $\mu$ $d_{z}/\sigma(d_{z})$"),
                  lambda objs, mask:abs(objs["muons"].dz/objs["muons"].dzErr)),
        ],
    ),
    "muon_ptErr_by_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 1, name="muon_ptErr_by_pt",
                                     label=r"PF $\mu$ $\sigma(p_{T})/p_{T}$"),
                  lambda objs, mask:abs(objs["muons"].ptErr/objs["muons"].pt)),
        ],
    ),
   "dsaMu_dsaMu_deltaR_cosmic": h.Histogram(
       [
        h.Axis(hist.axis.Regular(200, 0, 6, name="dsaMu_dsaMu_deltaR_cosmic2",
                         label=r"$\Delta R_{\rm cosmic}$(DSA $\mu$, DSA $\mu$)",),
            lambda objs, mask: (lambda mu1, mu2: np.sqrt(
                    (mu1.eta + mu2.eta)**2 +
                    (np.pi - np.abs(mu1.phi-mu2.phi))**2))(*ak.unzip(get_pairs(objs["dsaMuons"])))
        ),
     ],
    ),
   "muon_muon_deltaR_cosmic": h.Histogram(
       [
        h.Axis(hist.axis.Regular(200, 0, 6, name="muon_muon_deltaR_cosmic",
                         label=r"$\Delta R_{\rm cosmic}$(PF $\mu$, PF $\mu$)",),
            lambda objs, mask: (lambda mu1, mu2: np.sqrt(
                    (mu1.eta + mu2.eta)**2 +
                    (np.pi - np.abs(mu1.phi-mu2.phi))**2))(*ak.unzip(get_pairs(objs["muons"])))
        ),
     ],
    ),

   "Allmuon_Allmuon_deltaR_cosmic": h.Histogram(
       [
        h.Axis(hist.axis.Regular(200, 0, 6, name="Allmuon_Allmuon_deltaR_cosmic",
                         label=r"$\Delta R_{\rm cosmic}$($\mu$, $\mu$)",),
            lambda objs, mask: (lambda mu1, mu2: np.sqrt(
                    (mu1.eta + mu2.eta)**2 +
                    (np.pi - np.abs(mu1.phi-mu2.phi))**2))(*ak.unzip(get_pairs(objs["allMuons"])))
        ),
     ],
    ),
    "mu_lj_pfMu_vzSpread_dzSpread": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 20, name="mu_lj_pfMu_vzSpread",
                                     label="mu_lj_pfMu_vzSpread"),
                  lambda objs, mask:objs["mu_ljs"].vzSpread_pf),
            h.Axis(hist.axis.Regular(100, 0, 20, name="mu_lj_pfMu_dzSpread",
                                     label="mu_lj_pfMu_dzSpread"),
                  lambda objs, mask: objs["mu_ljs"].dzSpread_pf),
        ],
    ),
    "N_dsa_pairs": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="N_back_to_back_dsa",
                                     label=r"N DSA $\mu$ pairs"),
                   lambda objs, mask: ak.num(get_pairs(objs["dsaMuons"]))),
        ],
    ),
    "N_back_to_back_dsa": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="N_back_to_back_dsa",
                                     label=r"N cos (DSA $\mu$, DSA $\mu$) <= -0.95 "),
                   lambda objs, mask: ak.num(derived_objs["back_to_back_dsa_pairs"](objs))),
        ],
    ),
    "N_parallel_dsa": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="N_parallel_dsa",
                                     label=r"N cos (DSA $\mu$, DSA $\mu$) >= 0.95 "),
                   lambda objs, mask: ak.num(derived_objs["parallel_dsa_pairs"](objs))),
        ],
    ),
    "N_back_to_back_N_parellel_dsa": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, 0, 10, name="N_back_to_back_dsa",
                                     label=r"N cos (DSA $\mu$, DSA $\mu$) <= -0.95 "),
                   lambda objs, mask: (lambda v1, v2: ak.sum(np.cos(v1.deltaangle(v2)) <= -0.95, axis=1))
                                  (*ak.unzip(get_pairs(objs["dsaMuons"])))),
            h.Axis(hist.axis.Regular(10, 0, 10, name="N_parallel_dsa",
                                     label=r"N cos (DSA $\mu$, DSA $\mu$) >= 0.95 "),
                   lambda objs, mask: (lambda v1, v2: ak.sum(np.cos(v1.deltaangle(v2)) >= 0.95, axis=1))
                                  (*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "dsa_pair_3d_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_3d_distance",
                                     label=r" DSA-DSA 3D Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +
                                                                        (v1.vy - v2.vy)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(get_pairs(objs["dsaMuons"]))))
        ],
    ),
    "back_to_back_dsa_pair_3d_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back_to_back_dsa_pair_3d_distance",
                                     label=r"back to back DSA-DSA 3D Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +
                                                                        (v1.vy - v2.vy)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))))
        ],
    ),
    "parallel_dsa_pair_3d_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back_to_back_dsa_pair_3d_distance",
                                     label=r"back to back DSA-DSA 3D Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +
                                                                        (v1.vy - v2.vy)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))))
        ],
    ),
    "dsa_pair_xz_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_xz_distance",
                                     label=r" DSA-DSA xz Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(get_pairs(objs["dsaMuons"]))))
        ],
    ),
    "back_to_back_dsa_pair_xz_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back_to_back_dsa_pair_xz_distance",
                                     label=r"back to back DSA-DSA xz Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))))
        ],
    ),
    "parallel_dsa_pair_xz_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel_dsa_pair_xz_distance",
                                     label=r"back to back DSA-DSA xz Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))))
        ],
    ),
    "dsa_pair_yz_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_yz_distance",
                                     label=r" DSA-DSA yz Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vy - v2.vy)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(get_pairs(objs["dsaMuons"]))))
        ],
    ),
    "back_to_back_dsa_pair_yz_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back_to_back_dsa_pair_yz_distance",
                                     label=r"back to back DSA-DSA yz Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vy - v2.vy)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))))
        ],
    ),
    "parallel_dsa_pair_yz_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel_dsa_pair_yz_distance",
                                     label=r"parallel DSA-DSA yz Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vy - v2.vy)**2 +(v1.vz - v2.vz)**2))
                                                        (*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))))
        ],
    ),
    "dsa_pair_xy_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_xy_distance",
                                     label=r" DSA-DSA xz Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +(v1.vy - v2.vy)**2))
                                                        (*ak.unzip(get_pairs(objs["dsaMuons"]))))
        ],
    ),
    "back_to_back_dsa_pair_xy_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back_to_back_dsa_pair_xy_distance",
                                     label=r"back to back DSA-DSA xy Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +(v1.vy - v2.vy)**2))
                                                        (*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))))
        ],
    ),
    "parallel_dsa_pair_xy_distance": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel_dsa_pair_xy_distance",
                                     label=r"back to back DSA-DSA xy Distance "),
                  lambda objs, mask: (lambda v1, v2: np.sqrt((v1.vx - v2.vx)**2 +(v1.vy - v2.vy)**2))
                                                        (*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))))
        ],
    ),
    "dsa_pair_nearest_lj_index_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(15, 0, 15, name="dsa_pair_nearest_lj_index_diff",
                                     label=r" DSA-DSA pair abs( nearest LJ index) "),
                  lambda objs, mask: (lambda v1, v2, objs: abs(nearest_lj_index(v1, objs)  - nearest_lj_index(v2, objs)))(*ak.unzip(get_pairs(objs["dsaMuons"])), objs["ljs"])),
        ],
    ),
    "back_to_back_dsa_pair_nearest_lj_index_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(15, 0, 15, name="back_to_back_dsa_pair_nearest_lj_index_diff",
                                     label=r" back to back DSA-DSA pair abs(nearest LJ index difference) "),
                  lambda objs, mask: (lambda v1, v2, objs: abs(nearest_lj_index(v1, objs)  - nearest_lj_index(v2, objs)))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)), objs["ljs"])),
        ],
    ),
    "parallel_dsa_pair_nearest_lj_index_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(15, 0, 15, name="parallel_dsa_pair_nearest_lj_index_diff",
                                     label=r"parallel DSA-DSA pair abs(nearest LJ index difference) "),
                  lambda objs, mask: (lambda v1, v2, objs: abs(nearest_lj_index(v1, objs)  - nearest_lj_index(v2, objs)))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)), objs["ljs"])),
        ],
    ),
    "dsa_pair_vx_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_vx_diff",
                                     label=r" abs(DSA $\mu$1 Vx - , DSA $\mu$2 Vx ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vx - v2.vx))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "back_to_back_dsa_pair_vx_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back to back dsa_pair_vx_diff",
                                     label=r" back to back abs(DSA $\mu$1 Vx - , DSA $\mu$2 Vx ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vx - v2.vx))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_vx_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel dsa_pair_vx_diff",
                                     label=r" parallel abs(DSA $\mu$1 Vx -  DSA $\mu$2 Vx ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vx - v2.vx))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_vy_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_vx_diff",
                                     label=r" abs(DSA $\mu$1 Vy - DSA $\mu$2 Vy ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vy - v2.vy))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "back_to_back_dsa_pair_vy_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back to back dsa_pair_vy_diff",
                                     label=r" back to back abs(DSA $\mu$1 Vy - DSA $\mu$2 Vy ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vy - v2.vy))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_vy_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel dsa_pair_vy_diff",
                                     label=r" parallel abs(DSA $\mu$1 Vy - DSA $\mu$2 Vy ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vy - v2.vy))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_vz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_vx_diff",
                                     label=r" abs(DSA $\mu$1 Vz - DSA $\mu$2 Vz ) "),
                   lambda objs, mask: (lambda v1, v2: abs(v1.vz - v2.vz))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "back_to_back_dsa_pair_vz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back to back dsa_pair_vz_diff",
                                     label=r" back to back abs(DSA $\mu$1 Vz - DSA $\mu$2 Vz ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vz - v2.vz))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_vz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel dsa_pair_vz_diff",
                                     label=r" parallel abs(DSA $\mu$1 Vz - DSA $\mu$2 Vz ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.vz - v2.vz))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_dxy_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_dxy_diff",
                                     label=r" abs(DSA $\mu$1 $d_{xy}$ - DSA $\mu$2 $d_{xy}$ ) "),
                   lambda objs, mask: (lambda v1, v2: abs(v1.dxy - v2.dxy))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ]
    ),
    "back_to_back_dsa_pair_dxy_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back to back dsa_pair_dxy_diff",
                                     label=r" back to back abs(DSA $\mu$1 dxy - DSA $\mu$2 dxy ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.dxy - v2.dxy))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_dxy_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel dsa_pair_dxy_diff",
                                     label=r" parallel abs(DSA $\mu$1 dxy - DSA $\mu$2 dxy ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.dxy - v2.dxy))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_dz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="dsa_pair_dz_diff",
                                     label=r" abs(DSA $\mu$1 $d_z$ - DSA $\mu$2 $d_z$ ) "),
                   lambda objs, mask: (lambda v1, v2: abs(v1.dz - v2.dz))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "back_to_back_dsa_pair_dz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="back to back dsa_pair_dz_diff",
                                     label=r" back to back abs(DSA $\mu$1 dz - DSA $\mu$2 dz ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.dz - v2.dz))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_dz_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(500, 0, 500, name="parallel dsa_pair_dz_diff",
                                     label=r" parallel abs(DSA $\mu$1 dz - DSA $\mu$2 dz ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.dz - v2.dz))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_eta_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name="dsa_pair_eta_diff",
                                     label=r" abs(DSA $\mu$1 $\eta$ - DSA $\mu$2 $\eta$ ) "),
                   lambda objs, mask: (lambda v1, v2: abs(v1.eta - v2.eta))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "back_to_back_dsa_pair_eta_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 6, name="back to back dsa_pair_eta_diff",
                                     label=r" back to back abs(DSA $\mu$1 $\eta$ - DSA $\mu$1 $\eta$ ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.eta - v2.eta))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_eta_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, 7, name="parallel dsa_pair_eta_diff",
                                     label=r" parallel abs(DSA $\mu$1 $\eta$ - DSA $\mu$2 $\eta$ ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.eta - v2.eta))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_phi_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name="dsa_pair_phi_diff",
                                     label=r"$|\Delta\phi|$(DSA $\mu_1$, DSA $\mu_2$)"),
                   lambda objs, mask: (lambda v1, v2: abs(delta_phi(v1.phi, v2.phi)))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "back_to_back_dsa_pair_phi_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name="back to back dsa_pair_phi_diff",
                                     label=r"Back-to-back $|\Delta\phi|$(DSA $\mu_1$, DSA $\mu_2$)"),
                  lambda objs, mask: (lambda v1, v2: abs(delta_phi(v1.phi, v2.phi)))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_phi_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(100, 0, _ABS_DPHI_MAX, name="parallel dsa_pair_phi_diff",
                                     label=r"Parallel $|\Delta\phi|$(DSA $\mu_1$, DSA $\mu_2$)"),
                  lambda objs, mask: (lambda v1, v2: abs(delta_phi(v1.phi, v2.phi)))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_charge_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(5, 0, 5, name="dsa_pair_charge_diff",
                                     label=r" abs(DSA $\mu$1 charge - DSA $\mu$2 charge ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.charge - v2.charge))(*ak.unzip(get_pairs(objs["dsaMuons"])))),
        ],
    ),
    "back_to_back_dsa_pair_charge_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(5, 0, 5, name="back to back dsa_pair_charge_diff",
                                     label=r" back to back abs(DSA $\mu$1 $\phi$ - DSA $\mu$2 $\phi$ ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.charge - v2.charge))(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs)))),
        ],
    ),
    "parallel_dsa_pair_charge_diff": h.Histogram(
        [
            h.Axis(hist.axis.Regular(5, 0, 5, name="parallel dsa_pair_charge_diff",
                                     label=r" parallel abs(DSA $\mu$1 charge - DSA $\mu$2 charge ) "),
                  lambda objs, mask: (lambda v1, v2: abs(v1.charge - v2.charge))(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs)))),
        ],
    ),
    "dsa_pair_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 500, name="dsa_pair_pt1",
                                     label=r" DSA $\mu$1 $p_T$"),
                  lambda objs, mask: (lambda v1: v1.pt)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, 0, 500, name="dsa_pair_pt2",
                                     label=r" DSA $\mu$2 $p_T$"),
                  lambda objs, mask: (lambda v2: v2.pt)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 500, name="back_to_back_dsa_pair_pt1",
                                     label=r" back to back DSA $\mu$1 $p_T$"),
                  lambda objs, mask: (lambda v1: v1.pt)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, 0, 500, name="back_to_back_dsa_pair_pt2",
                                     label=r" back to back DSA $\mu$2 $p_T$"),
                  lambda objs, mask: (lambda v2: v2.pt)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_pt": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, 0, 500, name="parallel_dsa_pair_pt1",
                                     label=r" parallel DSA $\mu$1 $p_T$"),
                  lambda objs, mask: (lambda v1: v1.pt)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, 0, 500, name="parallel_dsa_pair_pt2",
                                     label=r" parallel DSA $\mu$2 $p_T$"),
                  lambda objs, mask: (lambda v2: v2.pt)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "dsa_pair_vx": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_vx 1",
                                     label=r" DSA $\mu$1 Vx"),
                  lambda objs, mask: (lambda v1: v1.vx)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_vx 2",
                                     label=r" DSA $\mu$2 Vx"),
                  lambda objs, mask: (lambda v2: v2.vx)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_vx": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_vx1",
                                     label=r" back to back DSA $\mu$1 Vx "),
                  lambda objs, mask: (lambda v1: v1.vx)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_vx2",
                                     label=r" back to back DSA $\mu$2 Vx "),
                  lambda objs, mask: (lambda v2: v2.vx)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_vx": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_vx1",
                                     label=r"parallel DSA $\mu$1 Vx "),
                  lambda objs, mask: (lambda v1: v1.vx)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_vx2",
                                     label=r"parallel DSA $\mu$2 Vx "),
                  lambda objs, mask: (lambda v2: v2.vx)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "dsa_pair_vy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_vy1",
                                     label=r" DSA $\mu$1 Vy"),
                  lambda objs, mask: (lambda v1: v1.vy)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_vy2",
                                     label=r" DSA $\mu$2 Vy"),
                  lambda objs, mask: (lambda v2: v2.vy)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_vy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_vy1",
                                     label=r" back to back DSA $\mu$1 Vy"),
                  lambda objs, mask: (lambda v1: v1.vy)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_vy2",
                                     label=r" back to back DSA $\mu$2 Vy"),
                  lambda objs, mask: (lambda v2: v2.vy)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_vy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_vy1",
                                     label=r" parallel DSA $\mu$1 Vy"),
                  lambda objs, mask: (lambda v1: v1.vy)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_vy2",
                                     label=r" parallel DSA $\mu$2 Vy"),
                  lambda objs, mask: (lambda v2: v2.vy)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "dsa_pair_vz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_vz1",
                                     label=r" DSA $\mu$1 Vz"),
                  lambda objs, mask: (lambda v1: v1.vz)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_vz2",
                                     label=r" DSA $\mu$2 Vz"),
                  lambda objs, mask: (lambda v2: v2.vz)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_vz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_vz1",
                                     label=r" back to back DSA $\mu$1 Vz"),
                  lambda objs, mask: (lambda v1: v1.vz)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_vz2",
                                     label=r" back to back DSA $\mu$2 Vz"),
                  lambda objs, mask: (lambda v2: v2.vz)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_vz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_vz1",
                                     label=r" parallel DSA $\mu$1 Vz"),
                  lambda objs, mask: (lambda v1: v1.vz)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_vz2",
                                     label=r" parallel DSA $\mu$2 Vz"),
                  lambda objs, mask: (lambda v2: v2.vz)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "dsa_pair_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_dxy1",
                                     label=r" DSA $\mu$1 dxy"),
                  lambda objs, mask: (lambda v1: v1.dxy)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_dxy2",
                                     label=r" DSA $\mu$2 dxy"),
                  lambda objs, mask: (lambda v2: v2.dxy)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_dxy1",
                                     label=r" back to back DSA $\mu$1 dxy"),
                  lambda objs, mask: (lambda v1: v1.dxy)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_dxy2",
                                     label=r" back to back DSA $\mu$2 dxy"),
                  lambda objs, mask: (lambda v2: v2.dxy)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_dxy": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_dxy1",
                                     label=r" parallel DSA $\mu$1 dxy"),
                  lambda objs, mask: (lambda v1: v1.dxy)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_dxy2",
                                     label=r" parallel DSA $\mu$2 dxy"),
                  lambda objs, mask: (lambda v2: v2.dxy)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
     "dsa_pair_dz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_dz1",
                                     label=r" DSA $\mu$1 dz"),
                  lambda objs, mask: (lambda v1: v1.dz)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="dsa_pair_dz2",
                                     label=r" DSA $\mu$2 dz"),
                  lambda objs, mask: (lambda v2: v2.dz)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_dz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_dz1",
                                     label=r" back to back DSA $\mu$1 dz"),
                  lambda objs, mask: (lambda v1: v1.dz)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="back_to_back_dsa_pair_dz2",
                                     label=r" back to back DSA $\mu$2 dz"),
                  lambda objs, mask: (lambda v2: v2.dz)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_dz": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_dz1",
                                     label=r" parallel DSA $\mu$1 dz"),
                  lambda objs, mask: (lambda v1: v1.dz)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -500, 500, name="parallel_dsa_pair_dz2",
                                     label=r" parallel DSA $\mu$2 dz"),
                  lambda objs, mask: (lambda v2: v2.dz)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "dsa_pair_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -7, 7, name="dsa_pair_eta1",
                                     label=r" DSA $\mu$1 $\eta$"),
                  lambda objs, mask: (lambda v1: v1.eta)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, -7, 7, name="dsa_pair_eta2",
                                     label=r" DSA $\mu$2 $\eta$"),
                  lambda objs, mask: (lambda v2: v2.eta)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -7, 7, name="back_to_back_dsa_pair_eta1",
                                     label=r" back to back DSA $\mu$1 $\eta$"),
                  lambda objs, mask: (lambda v1: v1.eta)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -7, 7, name="back_to_back_dsa_pair_eta2",
                                     label=r" back to back DSA $\mu$2 $\eta$"),
                  lambda objs, mask: (lambda v2: v2.eta)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_eta": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -7, 7, name="parallel_dsa_pair_eta1",
                                     label=r" parallel DSA $\mu$1 $\eta$"),
                  lambda objs, mask: (lambda v1: v1.eta)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -7, 7, name="parallel_dsa_pair_eta2",
                                     label=r" parallel DSA $\mu$2 $\eta$"),
                  lambda objs, mask: (lambda v2: v2.eta)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "dsa_pair_phi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -3.2, 3.2, name="dsa_pair_phi1",
                                     label=r" DSA $\mu$1 $\phi$"),
                  lambda objs, mask: (lambda v1: v1.phi)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(200, -3.2, 3.2, name="dsa_pair_phi2",
                                     label=r" DSA $\mu$2 $\phi$"),
                  lambda objs, mask: (lambda v2: v2.phi)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_phi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -3.2, 3.2, name="back_to_back_dsa_pair_phi1",
                                     label=r" back to back DSA $\mu$1 $\phi$"),
                  lambda objs, mask: (lambda v1: v1.phi)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -3.2, 3.2, name="back_to_back_dsa_pair_phi2",
                                     label=r" back to back DSA $\mu$2 $\phi$"),
                  lambda objs, mask: (lambda v2: v2.phi)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_phi": h.Histogram(
        [
            h.Axis(hist.axis.Regular(200, -3.2, 3.2, name="parallel_dsa_pair_phi1",
                                     label=r" parallel DSA $\mu$1 $\phi$"),
                  lambda objs, mask: (lambda v1: v1.phi)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(200, -3.2, 3.2, name="parallel_dsa_pair_phi2",
                                     label=r" parallel DSA $\mu$2 $\phi$"),
                  lambda objs, mask: (lambda v2: v2.phi)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "dsa_pair_charge": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, -5, 5, name="dsa_pair_charge1",
                                     label=r" DSA $\mu$1 charge"),
                  lambda objs, mask: (lambda v1: v1.charge)(*ak.unzip(get_pairs(objs["dsaMuons"]))[0:1])),
            h.Axis(hist.axis.Regular(10, -5, 5, name="dsa_pair_charge2",
                                     label=r" DSA $\mu$2 charge"),
                  lambda objs, mask: (lambda v2: v2.charge)(*ak.unzip(get_pairs(objs["dsaMuons"]))[1:2])),
        ],
    ),
    "back_to_back_dsa_pair_charge": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, -5, 5, name="back_to_back_dsa_pair_charge1",
                                     label=r" back to back DSA $\mu$1 charge"),
                  lambda objs, mask: (lambda v1: v1.charge)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(10, -5, 5, name="back_to_back_dsa_pair_charge2",
                                     label=r" back to back DSA $\mu$2 charge"),
                  lambda objs, mask: (lambda v2: v2.charge)(*ak.unzip(derived_objs["back_to_back_dsa_pairs"](objs))[1:2])),
        ],
    ),
    "parallel_dsa_pair_charge": h.Histogram(
        [
            h.Axis(hist.axis.Regular(10, -5, 5, name="parallel_dsa_pair_charge1",
                                     label=r" parallel DSA $\mu$1 charge"),
                  lambda objs, mask: (lambda v1: v1.charge)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[0:1])),
            h.Axis(hist.axis.Regular(10, -5, 5, name="parallel_dsa_pair_charge2",
                                     label=r" parallel DSA $\mu$2 charge"),
                  lambda objs, mask: (lambda v2: v2.charge)(*ak.unzip(derived_objs["parallel_dsa_pairs"](objs))[1:2])),
        ],
    ),

    # corrections study (sidm/studies/corrections). Filled with the event
    # weights; with syst_hists=True every weight category is on the syst axis.
    # weight_* hists need the corrections on (SidmProcessor's default), *_sf hists the
    # corresponding object correction (applied or monitored).
    "pileup_nTrueInt": h.Histogram([
        # nTrueInt is integer in UL simulation: bins centred on the integers, since on
        # 0-100 floating-point rounding puts 29, 57 and 58 in the bin below
        h.Axis(hist.axis.Regular(100, -0.5, 99.5, name="nTrueInt", label="true number of interactions"),
               lambda objs, mask: objs["pileup"].nTrueInt),
    ]),
    "pv_npvsGood": h.Histogram([
        h.Axis(hist.axis.Regular(80, 0, 80, name="npvsGood", label="good primary vertices"),
               lambda objs, mask: objs["pvs"].npvsGood),
    ]),
    "weight_pileup": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 2, name="w", label="pileup weight"),
               lambda objs, mask: objs["weight_factors"].pileup),
    ]),
    "weight_pileup_halfwidth": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0, 0.25, name="w", label="pileup weight (up - down) / (2 nominal)"),
               lambda objs, mask: (objs["weight_factors"].pileupUp - objs["weight_factors"].pileupDown)
                                  / (2 * objs["weight_factors"].pileup)),
    ]),
    "weight_l1_prefiring": h.Histogram([
        # bins centred on multiples of 0.001, so a weight of exactly one is in range
        h.Axis(hist.axis.Regular(60, 0.9405, 1.0005, name="w", label="L1 prefiring weight"),
               lambda objs, mask: objs["weight_factors"].l1_prefiring),
    ]),
    "weight_muon_id": h.Histogram([
        h.Axis(hist.axis.Regular(120, 0.95, 1.01, name="w", label="muon ID SF, product over the event"),
               lambda objs, mask: objs["weight_factors"].muon_id),
    ]),
    "weight_electron_reco": h.Histogram([
        h.Axis(hist.axis.Regular(150, 0.9, 1.05, name="w", label="electron reconstruction SF, product over the event"),
               lambda objs, mask: objs["weight_factors"].electron_reco),
    ]),
    "weight_photon_pixel_veto": h.Histogram([
        h.Axis(hist.axis.Regular(110, 0.5, 1.05, name="w", label="photon pixel-veto SF, product over the event"),
               lambda objs, mask: objs["weight_factors"].photon_pixel_veto),
    ]),
    "lj_pfMuon_muon_id_sf": h.Histogram([
        h.Axis(hist.axis.Variable([5, 10, 15, 20, 30, 50, 100, 500], name="pt", label=r"lepton-jet PF muon $p_T$ (GeV)"),
               lambda objs, mask: lj_constituents(objs, "pfMuons", "muon_id").pt),
        h.Axis(hist.axis.Regular(80, 0.97, 1.01, name="sf", label="muon ID SF"),
               lambda objs, mask: lj_constituent_sf(objs, "pfMuons", "muon_id")),
    ]),
    "lj_electron_electron_reco_sf": h.Histogram([
        h.Axis(hist.axis.Variable([10, 15, 20, 30, 50, 100, 500], name="pt", label=r"lepton-jet electron $p_T$ (GeV)"),
               lambda objs, mask: lj_constituents(objs, "electrons", "electron_reco").pt),
        h.Axis(hist.axis.Regular(50, 0.95, 1.05, name="sf", label="electron reconstruction SF"),
               lambda objs, mask: lj_constituent_sf(objs, "electrons", "electron_reco")),
    ]),
    "lj_photon_photon_pixel_veto_sf": h.Histogram([
        h.Axis(hist.axis.Boolean(name="barrel", label="supercluster in the barrel"),
               lambda objs, mask: lj_constituents(objs, "photons", "photon_pixel_veto").isScEtaEB),
        h.Axis(hist.axis.Regular(60, 0.85, 1.0, name="sf", label="photon pixel-veto SF"),
               lambda objs, mask: lj_constituent_sf(objs, "photons", "photon_pixel_veto")),
    ]),
    "lj_electron_eCorr": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0.6, 1.6, name="eCorr", label="lepton-jet electron eCorr"),
               lambda objs, mask: lj_constituents(objs, "electrons").eCorr),
    ]),
    "lj_photon_eCorr": h.Histogram([
        h.Axis(hist.axis.Regular(100, 0.6, 1.6, name="eCorr", label="lepton-jet photon eCorr"),
               lambda objs, mask: lj_constituents(objs, "photons").eCorr),
    ]),
    "lj_electron_energy_variations": h.Histogram([
        h.Axis(hist.axis.Integer(0, 4, name="variation", label="dEscaleUp, dEscaleDown, dEsigmaUp, dEsigmaDown"),
               lambda objs, mask: egm_energy_variation_index(objs, "electrons")),
        h.Axis(hist.axis.Boolean(name="nonzero", label="variation is non-zero"),
               lambda objs, mask: egm_energy_variations(objs, "electrons") != 0),
    ]),
    "lj_photon_energy_variations": h.Histogram([
        h.Axis(hist.axis.Integer(0, 4, name="variation", label="dEscaleUp, dEscaleDown, dEsigmaUp, dEsigmaDown"),
               lambda objs, mask: egm_energy_variation_index(objs, "photons")),
        h.Axis(hist.axis.Boolean(name="nonzero", label="variation is non-zero"),
               lambda objs, mask: egm_energy_variations(objs, "photons") != 0),
    ]),
    "lj_pfMuon_absdxy_log": h.Histogram([
        h.Axis(log_axis(50, 1e-4, 50, "dxy", r"lepton-jet PF muon $|d_{xy}|$ (cm)"),
               lambda objs, mask: abs(lj_constituents(objs, "pfMuons").dxy)),
    ]),
    "lj_pfMuon_pixelHits": h.Histogram([
        h.Axis(hist.axis.Integer(0, 8, name="pixel", label="lepton-jet PF muon pixel hits"),
               lambda objs, mask: ak.values_astype(lj_constituents(objs, "pfMuons").trkNumPixelHits, np.int64)),
    ]),
    "lj_pfMuon_nearest_muon_dR": h.Histogram([
        h.Axis(log_axis(50, 1e-3, 10, "dr", r"$\Delta R$(lepton-jet PF muon, nearest muon)"),
               lambda objs, mask: lj_pfmuon_nearest_muon_dr(objs)),
    ]),
    "lj_pfMuon_tnp_phase_space": h.Histogram([
        h.Axis(hist.axis.Boolean(name="displaced", label=r"$|d_{xy}|$ > 0.2 cm"),
               lambda objs, mask: abs(lj_constituents(objs, "pfMuons").dxy) > 0.2),
        h.Axis(hist.axis.Boolean(name="few_pixel_hits", label="at most 2 pixel hits"),
               lambda objs, mask: lj_constituents(objs, "pfMuons").trkNumPixelHits <= 2),
        h.Axis(hist.axis.Boolean(name="close_muon", label=r"another muon within $\Delta R$ < 0.3"),
               lambda objs, mask: lj_pfmuon_nearest_muon_dr(objs) < 0.3),
    ]),
    "lj_muon_composition": h.Histogram([
        h.Axis(hist.axis.Integer(0, 5, name="pf", label="PF muons in the lepton jet"),
               lambda objs, mask: ak.values_astype(objs["ljs"].pfMu_n, np.int64)),
        h.Axis(hist.axis.Integer(0, 5, name="dsa", label="DSA muons in the lepton jet"),
               lambda objs, mask: ak.values_astype(objs["ljs"].dsaMu_n, np.int64)),
    ]),
    "lj_electron_id": h.Histogram([
        h.Axis(hist.axis.Boolean(name="wp90", label="passes mvaFall17V2noIso_WP90"),
               lambda objs, mask: lj_constituents(objs, "electrons").mvaFall17V2noIso_WP90),
        h.Axis(hist.axis.Boolean(name="wp80", label="passes mvaFall17V2noIso_WP80"),
               lambda objs, mask: lj_constituents(objs, "electrons").mvaFall17V2noIso_WP80),
        h.Axis(hist.axis.Boolean(name="missing_hits", label="at least one missing inner hit"),
               lambda objs, mask: lj_constituents(objs, "electrons").lostHits >= 1),
    ]),
    "lj_photon_genE_dR": h.Histogram([
        h.Axis(log_axis(50, 1e-3, 10, "dr", r"$\Delta R$(lepton-jet photon, nearest gen electron)"),
               lambda objs, mask: lj_photon_nearest_gen_dr(objs, objs["genEs"])),
    ]),
    "lj_photon_genPhoton_dR": h.Histogram([
        h.Axis(log_axis(50, 1e-3, 10, "dr", r"$\Delta R$(lepton-jet photon, nearest gen photon)"),
               lambda objs, mask: lj_photon_nearest_gen_dr(objs, derived_objs["genPhotons"](objs))),
    ]),
    "lj_has_matched_jet": h.Histogram([
        h.Axis(hist.axis.Boolean(name="has_jet", label="lepton jet has a matched jet"),
               lambda objs, mask: ~ak.is_none(objs["ljs"].matched_jet, axis=1)),
    ]),
    "lj_matched_jet_lepfrac_jec": h.Histogram([
        h.Axis(hist.axis.Regular(40, 0, 1, name="lepfrac", label="lepton fraction of the matched jet"),
               lambda objs, mask: lj_with_matched_jet(objs).lepton_fraction),
        h.Axis(hist.axis.Regular(100, 0.4, 1.4, name="jec", label="JEC factor of the matched jet"),
               lambda objs, mask: 1 / (1 - lj_with_matched_jet(objs).matched_jet.rawFactor)),
    ]),
    "lj_isolation_analysis": lj_isolation_hist("analysis"),
    "lj_isolation_raw": lj_isolation_hist("raw"),
    "lj_isolation_jes_up": lj_isolation_hist("jes_up"),
    "lj_isolation_jes_down": lj_isolation_hist("jes_down"),
    "lj_isolation_jer": lj_isolation_hist("jer"),
    "lj_isolation_raw_flips": lj_isolation_flip_hist("raw"),
    "lj_isolation_jes_up_flips": lj_isolation_flip_hist("jes_up"),
    "lj_isolation_jes_down_flips": lj_isolation_flip_hist("jes_down"),
    "lj_isolation_jer_flips": lj_isolation_flip_hist("jer"),

    # ABCD limit inputs (shape_tools, "the 6D inclusive layout"); the _iso_up ones have
    # both isolations scaled by 1.10, for the jet energy uncertainty
    "abcd6d_2mu2e": abcd6d_hist("2mu2e"),
    "abcd6d_4mu": abcd6d_hist("4mu"),
    "abcd6d_2mu2e_iso_up": abcd6d_hist("2mu2e", iso_scale=1.10),
    "abcd6d_4mu_iso_up": abcd6d_hist("4mu", iso_scale=1.10),

    # muon-LJ leading mu-mu pair: decay angle in the pair rest frame and its companions
    "mu_lj_mumu_absCosTheta": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta",
                                  label=r"$|\cos\theta^*|$ (leading $\mu\mu$ pair, pair rest frame)"),
                "absCosTheta"),
        ],
    ),
    "mu_lj_mumu_ptRatio": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(50, 0, 1, name="ptRatio",
                                  label=r"$p_T^{sub}/p_T^{lead}$ (leading $\mu\mu$ pair)"),
                "ptRatio"),
        ],
    ),
    "mu_lj_mumu_ptRatio_vs_absCosTheta": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="ptRatio",
                                  label=r"$p_T^{sub}/p_T^{lead}$"),
                "ptRatio"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_pt": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_LJPT_BINS, name="lj_pt",
                                   label=r"$\mu$-type LJ $p_T$ [GeV]"),
                "ljPt"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_mass": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_MASS_BINS, name="mumu_mass",
                                   label=r"$m_{\mu\mu}$ [GeV]"),
                "mass"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_iso": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_ISO_BINS, name="lj_iso",
                                   label=r"$\mu$-type LJ isolation"),
                "iso"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_minDxy": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_DXY_BINS, name="minDxy",
                                   label=r"min $|d_{xy}|$ of the two muons (w.r.t. PV) [cm]"),
                "minDxy"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_maxDxy": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_DXY_BINS, name="maxDxy",
                                   label=r"max $|d_{xy}|$ of the two muons (w.r.t. PV) [cm]"),
                "maxDxy"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_nDsa": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.IntCategory([0, 1, 2], name="nDsa",
                                      label="Number of DSA muons in the pair"),
                "nDsa"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_subMuPt": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_MUPT_BINS, name="subMuPt",
                                   label=r"Subleading $\mu$ $p_T$ [GeV]"),
                "subPt"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_vxySpread_mu": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_SPREAD_BINS, name="vxySpread_mu",
                                   label=r"LJ vxySpread$_\mu$ [cm]"),
                "vxySpreadMu"),
        ],
    ),
    "mu_lj_mumu_absCosTheta_vs_dzSpread_mu": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            mulj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_SPREAD_BINS, name="dzSpread_mu",
                                   label=r"LJ dzSpread$_\mu$ [cm]"),
                "dzSpreadMu"),
        ],
    ),

    # event-level pairing of the two muon-LJ decay angles
    "mulj_pair_absCosTheta0_vs_absCosTheta1": h.Histogram(
        [
            mulj_pair_absCosTheta_axis(
                hist.axis.Regular(10, 0, 1, name="cosTheta0",
                                  label=r"$|\cos\theta^*|$ (leading $\mu$-LJ)"),
                0),
            mulj_pair_absCosTheta_axis(
                hist.axis.Regular(10, 0, 1, name="cosTheta1",
                                  label=r"$|\cos\theta^*|$ (subleading $\mu$-LJ)"),
                1),
        ],
        evt_mask=mulj_pair_evt_mask,
    ),
    "mulj_pair_absCosTheta_vs_mjj": h.Histogram(
        [
            mulj_pair_axis(
                hist.axis.Regular(5, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            h.Axis(
                hist.axis.Variable(MULJ_PAIR_MJJ_BINS, name="mjj",
                                   label=r"$m(\mu\mathrm{LJ}, \mu\mathrm{LJ})$ [GeV]"),
                mulj_pair_mjj),
        ],
        evt_mask=mulj_pair_evt_mask,
    ),

    # the same decay angle and its companions for the leading electron pair of egamma-type LJs
    "egm_lj_ee_absCosTheta": h.Histogram(
        [
            egmlj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta",
                                  label=r"$|\cos\theta^*|$ (leading $ee$ pair, pair rest frame)"),
                "absCosTheta"),
        ],
    ),
    "egm_lj_ee_ptRatio": h.Histogram(
        [
            egmlj_pair_axis(
                hist.axis.Regular(50, 0, 1, name="ptRatio",
                                  label=r"$p_T^{sub}/p_T^{lead}$ (leading $ee$ pair)"),
                "ptRatio"),
        ],
    ),
    "egm_lj_ee_dR": h.Histogram(
        [
            egmlj_pair_axis(
                hist.axis.Regular(50, 0, 0.5, name="ee_dR",
                                  label=r"$\Delta R(e^{lead}, e^{sub})$"),
                "dR"),
        ],
    ),
    "egm_lj_ee_absCosTheta_vs_mass": h.Histogram(
        [
            egmlj_pair_axis(
                hist.axis.Regular(25, 0, 1, name="cosTheta", label=r"$|\cos\theta^*|$"),
                "absCosTheta"),
            egmlj_pair_axis(
                hist.axis.Variable(MULJ_PAIR_MASS_BINS, name="ee_mass",
                                   label=r"$m_{ee}$ [GeV]"),
                "mass"),
        ],
    ),

    # event-level decay-plane observables of the two leading qualifying LJs (either type)
    "lj_pair_cosThetaA0_vs_cosThetaA1": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(20, -1, 1, name="cosThetaA0",
                                  label=r"$\cos\theta_A$ (leading LJ)"),
                "cosThetaA0"),
            lj_pair_axis(
                hist.axis.Regular(20, -1, 1, name="cosThetaA1",
                                  label=r"$\cos\theta_A$ (subleading LJ)"),
                "cosThetaA1"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),
    "lj_pair_Phi": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(24, -math.pi, math.pi, name="Phi",
                                  label=r"$\Phi$ between the two LJ decay planes"),
                "Phi"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),
    "lj_pair_planeAngle": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(18, 0, math.pi/2, name="planeAngle",
                                  label=r"Angle between the two LJ decay planes"),
                "planeAngle"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),

    "lj_pair_ptAsym": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(20, 0, 1, name="ptAsym",
                                  label=r"$|p_T^0 - p_T^1| / (p_T^0 + p_T^1)$ of the two LJ pairs"),
                "ptAsym"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),
    "lj_pair_ptVecSum": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(40, 0, 400, name="ptVecSum",
                                  label=r"$p_T$ of the two LJ pairs' vector sum [GeV]"),
                "ptVecSum"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),
    "lj_pair_met": h.Histogram(
        [
            lj_pair_met_axis(
                hist.axis.Regular(40, 0, 400, name="met", label=r"PF $p_T^{miss}$ [GeV]"),
                "met"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),
    "lj_pair_metCorr": h.Histogram(
        [
            lj_pair_met_axis(
                hist.axis.Regular(40, 0, 400, name="metCorr",
                                  label=r"DSA-corrected $p_T^{miss}$ [GeV]"),
                "metCorr"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),
    "lj_pair_metCorr_vs_ptVecSum": h.Histogram(
        [
            lj_pair_met_axis(
                hist.axis.Regular(20, 0, 400, name="metCorr",
                                  label=r"DSA-corrected $p_T^{miss}$ [GeV]"),
                "metCorr"),
            lj_pair_axis(
                hist.axis.Regular(20, 0, 400, name="ptVecSum",
                                  label=r"$p_T$ of the two LJ pairs' vector sum [GeV]"),
                "ptVecSum"),
        ],
        evt_mask=lj_pair_evt_mask,
    ),

    # the same decay-plane observables built from the gen record (signal only)
    "gen_pair_Phi": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(24, -math.pi, math.pi, name="Phi",
                                  label=r"Gen $\Phi$ between the two $Z_d$ decay planes"),
                "Phi", gen=True),
        ],
        evt_mask=gen_pair_evt_mask,
    ),
    "gen_pair_planeAngle": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(18, 0, math.pi/2, name="planeAngle",
                                  label=r"Gen angle between the two $Z_d$ decay planes"),
                "planeAngle", gen=True),
        ],
        evt_mask=gen_pair_evt_mask,
    ),
    "gen_pair_cosThetaA0_vs_cosThetaA1": h.Histogram(
        [
            lj_pair_axis(
                hist.axis.Regular(20, -1, 1, name="cosThetaA0",
                                  label=r"Gen $\cos\theta_A$ (leading $Z_d$)"),
                "cosThetaA0", gen=True),
            lj_pair_axis(
                hist.axis.Regular(20, -1, 1, name="cosThetaA1",
                                  label=r"Gen $\cos\theta_A$ (subleading $Z_d$)"),
                "cosThetaA1", gen=True),
        ],
        evt_mask=gen_pair_evt_mask,
    ),
}
