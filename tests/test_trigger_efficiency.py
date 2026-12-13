"""Synthetic checks of the helpers of the trigger-efficiency histograms and of the trigger
corrections (sidm/studies/systematics/trigger_efficiency.md); no dataset access. The corrections
are checked on a correctionlib file written from a synthetic proposal and on the one in
sidm/data/corrections."""

import tempfile
import unittest
from pathlib import Path

import awkward as ak
import hist
import numpy as np
from coffea.nanoevents.methods import vector

from sidm.definitions.cuts import evt_cut_defs
from sidm.definitions.hists import (TRIGGER_EGAMMA_REFERENCE, TRIGGER_L1_DIMU, TRIGGER_L1_SINGLE,
                                    TRIGGER_NOL2MATCH, any_bit, egamma_object_dR,
                                    egamma_reference_code, has_two_lj_muons, levels_present,
                                    run_period_code, trigger_gen_displacement, trigger_l1_code,
                                    trigger_lj_muons, trigger_sf_inputs)
from sidm.definitions.objects import dsa_probe_muons, egamma_environment
from sidm.studies.systematics import systematics_study as sysstudy
from sidm.tools.corrections import Corrections, EventWeights, import_correctionlib

TRIGGER_CORRECTIONS = ["trigger_sf", "trigger_dR", "trigger_reference", "trigger_displacement"]


def proposal():
    """A trigger proposal in the layout of trigger_sf_proposal.json (14_trigger_corrections.ipynb)
    with values that tell its bins apart: the 4mu map 0.9 - 0.01 * (i + j), the 2mu2e factors 0.8
    to 0.5"""
    i, j = np.indices((4, 4))
    return {"abseta_edges": [0, 0.9, 1.2, 2.0, 2.4],
            "4Mu": {"sf": (0.9 - 0.01 * (i + j)).tolist(), "stat": np.full((4, 4), 0.002).tolist(),
                    "reference_relative": np.full((4, 4), 0.03).tolist()},
            "2Mu2E": {"sf": [0.8, 0.7, 0.6, 0.5], "dR": [0.08, 0.07, 0.06, 0.05],
                      "stat": [0.01, 0.02, 0.03, 0.04], "reference_relative": [0.02, 0.1, 0.05, 0.2]}}


def dark_photon(vx, vy, muons):
    """A generated dark photon produced at (vx, vy) that decays to the given muons"""
    return {"vx": vx, "vy": vy, "children": muons}


def lj_muon(pt, phi, eta=0.0):
    """A lepton-jet muon with the fields the trigger helpers read"""
    return {"pt": pt, "eta": eta, "phi": phi, "mass": 0.105658}


def tag_muon(idx, phi=0.0, charge=1, eta=0.0):
    """A reconstructed tight, isolated, prompt muon with the fields of the Z -> mumu probes"""
    return {"idx": idx, "pt": 45.0, "eta": eta, "phi": phi, "mass": 0.105658, "charge": charge,
            "tightId": True, "isTracker": True, "pfRelIso04_all": 0.05, "dxy": 0.001, "dz": 0.01}


def gen_muon(vx, vy, px, py):
    """A generated muon starting at (vx, vy) with transverse momentum (px, py)"""
    return {"vx": vx, "vy": vy, "px": px, "py": py, "pt": float(np.hypot(px, py))}


class TriggerEfficiencyTest(unittest.TestCase):
    """The lepton-jet muons of the signal, its generated displacement, the tag of the Z probes, and
    the trigger flags of the version-2 histograms"""

    def test_lj_muons_are_the_two_leading_of_all_muon_lepton_jets(self):
        """The two highest-pT muons across the muon-type lepton jets, with their dR and the number
        of lepton-jet muons; an event with one lepton-jet muon is left out"""
        muons = ak.with_name(ak.Array([[[lj_muon(30, 0.0), lj_muon(60, 0.01)], [lj_muon(45, 3.0)]],
                                       [[lj_muon(50, 1.0), lj_muon(40, 1.02)]],
                                       [[lj_muon(70, 0.5)]]]),
                             "PtEtaPhiMLorentzVector", behavior=vector.behavior)
        objs = {"mu_ljs": ak.zip({"muons": muons}, depth_limit=2, behavior=vector.behavior)}
        mask = has_two_lj_muons(objs)
        self.assertEqual(ak.to_list(mask), [True, True, False])
        out = trigger_lj_muons(objs, mask)
        self.assertEqual(ak.to_list(out["lead"].pt), [60, 50])
        self.assertEqual(ak.to_list(out["sub"].pt), [45, 40])
        np.testing.assert_allclose(ak.to_list(out["dR"]), [2.99, 0.02], atol=1e-6)
        self.assertEqual(ak.to_list(out["n_mu"]), [3, 2])

    def test_gen_displacement_takes_the_largest_lxy_and_d0(self):
        """L_xy from the dark photon's production to its decay, d0 of each muon's line of flight
        from the production point; a dark photon without recorded muons is skipped"""
        def dark(vx, vy, muons):
            return {"vx": vx, "vy": vy, "children": muons}
        # decays 10 cm along x from (0.1, 0): one muon along x (d0 = 0), one at 53 degrees
        # (d0 = 10 * 40 / 50 = 8 cm)
        first = dark(0.1, 0.0, [gen_muon(10.1, 0.0, 50.0, 0.0), gen_muon(10.1, 0.0, 30.0, 40.0)])
        # decays 3 cm along y, both muons along y (d0 = 0)
        second = dark(0.0, 0.0, [gen_muon(0.0, 3.0, 0.0, 20.0), gen_muon(0.0, 3.0, 0.0, 30.0)])
        empty = dark(0.0, 0.0, [])
        objs = {"genAs_toMu": ak.Array([[first], [second, empty]])}
        lxy, d0 = trigger_gen_displacement(objs, slice(None))
        np.testing.assert_allclose(ak.to_list(lxy), [10.0, 3.0])
        np.testing.assert_allclose(ak.to_list(d0), [8.0, 0.0], atol=1e-9)

    def test_z_probes_carry_their_tag(self):
        """Each probe of a pair of two tags carries the other muon's pT and eta as its tag (here
        m = 94 GeV)"""
        muons = ak.with_name(ak.Array([[tag_muon(0, eta=0.3), tag_muon(1, phi=np.pi, charge=-1, eta=-0.3)]]),
                             "PtEtaPhiMLorentzVector", behavior=vector.behavior)
        probes = dsa_probe_muons({"muonsRaw": muons})
        by_idx = dict(zip(ak.to_list(probes.idx[0]), ak.to_list(probes.tag_eta[0])))
        self.assertEqual(by_idx, {0: -0.3, 1: 0.3})
        self.assertEqual(ak.to_list(probes.tag_pt[0]), [45.0, 45.0])

    def test_any_bit_is_the_or_of_the_named_bits(self):
        """An event fires the flag when any of the named L1 seeds fired"""
        objs = {"l1": ak.Array([{"DoubleMu_15_7": True, "SingleMu22": False},
                                {"DoubleMu_15_7": False, "SingleMu22": True},
                                {"DoubleMu_15_7": False, "SingleMu22": False}])}
        self.assertEqual(ak.to_list(any_bit("l1", ("DoubleMu_15_7", "SingleMu22"))(objs)), [True, True, False])
        self.assertEqual(ak.to_list(any_bit("l1", ("DoubleMu_15_7",))(objs)), [True, False, False])

    def test_any_bit_counts_a_missing_bit_as_not_fired(self):
        """A path the file's menu lacks does not fire, and an OR with a path it has still works"""
        objs = {"hlt": ak.Array([{"A": True}, {"A": False}])}
        self.assertEqual(ak.to_list(any_bit("hlt", ("B",))(objs)), [False, False])
        self.assertEqual(ak.to_list(any_bit("hlt", ("A", "B"))(objs)), [True, False])

    def test_levels_present_needs_every_stage_bit(self):
        """The stage histograms keep a file only when its menus hold every seed and path they read"""
        l1 = ak.Array([{name: False for name in TRIGGER_L1_DIMU + TRIGGER_L1_SINGLE}] * 2)
        full = {"l1": l1, "hlt": ak.Array([{name: False for name in TRIGGER_NOL2MATCH}] * 2)}
        self.assertEqual(list(levels_present(full)), [True, True])
        partial = {"l1": l1, "hlt": ak.Array([{TRIGGER_NOL2MATCH[1]: False}] * 2)}
        self.assertEqual(list(levels_present(partial)), [False, False])


    def test_trigger_sf_inputs_follow_the_candidate_pair(self):
        """A 4mu pair gives the |eta| of its two lepton jets, a 2mu2e pair those of its muon-type and
        egamma-type lepton jets, an event without a pair zeros; gen_d0 is the largest |d0| of the
        muons of the dark photons, 0 without them"""
        # d0 = 8 cm for the second muon (see test_gen_displacement_takes_the_largest_lxy_and_d0)
        displaced = dark_photon(0.1, 0.0, [gen_muon(10.1, 0.0, 50.0, 0.0), gen_muon(10.1, 0.0, 30.0, 40.0)])
        prompt = dark_photon(0.0, 0.0, [gen_muon(0.0, 3.0, 0.0, 20.0), gen_muon(0.0, 3.0, 0.0, 30.0)])
        objs = {"hlt": ak.Array([{"A": True}] * 3),
                "candidate_mu_ljs": ak.Array([[{"eta": 0.5}, {"eta": -2.3}], [{"eta": 1.0}], []]),
                "candidate_egm_ljs": ak.Array([[], [{"eta": -0.1}], []]),
                "genAs_toMu": ak.Array([[displaced], [], [prompt]])}
        inputs = trigger_sf_inputs(objs)
        self.assertEqual(inputs["n_mu_ljs"].tolist(), [2, 1, 0])
        np.testing.assert_allclose(inputs["abseta_1"], [0.5, 1.0, 0.0])
        np.testing.assert_allclose(inputs["abseta_2"], [2.3, 0.1, 0.0])
        np.testing.assert_allclose(inputs["gen_d0"], [8.0, 0.0, 0.0], atol=1e-9)
        self.assertEqual(inputs["n_mu_ljs"].dtype, np.int64)

    def test_trigger_correction_file_holds_the_proposal(self):
        """The four corrections of the file: the 4mu map and the 2mu2e factor by pair type (1
        otherwise, |eta| clamped), their shifts, and the EXO-21-006 rule in d0"""
        import_correctionlib()
        import correctionlib  # pylint: disable=import-outside-toplevel,import-error
        with tempfile.TemporaryDirectory() as tmp:
            path = sysstudy.write_trigger_correction(proposal(), Path(tmp) / "trigger.json")
            cset = correctionlib.CorrectionSet.from_file(str(path))
        n = np.array([2, 2, 1, 1, 0])
        a1, a2 = np.array([0.5, 2.6, 1.0, 2.6, 0.5]), np.array([2.2, 1.0, 0.3, 0.3, 0.5])
        np.testing.assert_allclose(cset["trigger_sf"].evaluate(n, a1, a2, "nominal"),
                                   [0.87, 0.86, 0.7, 0.5, 1.0])
        np.testing.assert_allclose(cset["trigger_sf"].evaluate(n, a1, a2, "up"),
                                   [0.872, 0.862, 0.72, 0.54, 1.0])
        np.testing.assert_allclose(cset["trigger_dR"].evaluate(n, a1, a2, "nominal"), np.ones(5))
        np.testing.assert_allclose(cset["trigger_dR"].evaluate(n, a1, a2, "down"),
                                   [1.0, 1.0, 0.63 / 0.7, 0.45 / 0.5, 1.0])
        np.testing.assert_allclose(cset["trigger_reference"].evaluate(n, a1, a2, "up"),
                                   [1.03, 1.03, 1.1, 1.2, 1.0])
        d0 = np.array([0.0, 10.0, 55.0, 100.0, 300.0])
        c = np.array([1.0, 0.99, 0.975, 0.96, 0.96])
        u = np.array([0.0, 0.10, 0.225, 0.35, 0.35])
        disp = cset["trigger_displacement"]
        np.testing.assert_allclose(disp.evaluate(d0, "nominal"), c ** 2)
        np.testing.assert_allclose(disp.evaluate(d0, "up"), c ** 2 * (1 + 2 * u))
        np.testing.assert_allclose(disp.evaluate(d0, "down"), c ** 2 * (1 - 2 * u))

    def test_trigger_corrections_apply_where_the_channel_requires_the_trigger(self):
        """Only channels whose event cuts include the trigger get the trigger factors; an event
        without a pair or dark photons gets 1 in every variation, and the shifts of the 2mu2e dR
        dependence leave a 4mu pair alone"""
        corrector = Corrections("2018", names=TRIGGER_CORRECTIONS)
        self.assertEqual(corrector.trigger_corrections(["pass triggers", "PV filter", "4mu"]),
                         TRIGGER_CORRECTIONS)
        self.assertEqual(corrector.trigger_corrections(["PV filter", "4mu"]), [])
        inputs = {"n_mu_ljs": np.array([2, 1, 0]), "abseta_1": np.array([0.5, 0.5, 0.5]),
                  "abseta_2": np.array([0.5, 0.0, 0.5]), "gen_d0": np.array([0.0, 0.0, 0.0])}
        weights = EventWeights(3)
        corrector.add_trigger_weights(weights, inputs, TRIGGER_CORRECTIONS)
        self.assertEqual(weights.names, TRIGGER_CORRECTIONS)
        for name in TRIGGER_CORRECTIONS:
            for shift in (None, "Up", "Down"):
                self.assertAlmostEqual(weights.factor(name, shift)[2], 1.0)
        self.assertLess(weights.factor("trigger_sf")[1], weights.factor("trigger_sf")[0])
        self.assertAlmostEqual(weights.factor("trigger_dR", "Up")[0], 1.0)
        self.assertGreater(weights.factor("trigger_dR", "Up")[1], 1.0)
        with self.assertRaises(KeyError):
            corrector.add_trigger_weights(EventWeights(3), {"n_mu_ljs": inputs["n_mu_ljs"]}, ["trigger_sf"])


def lj(pt, phi, muon_n, eta=0.0, mass=0.0):
    """A lepton jet with the fields the EGamma cross-check reads"""
    return {"pt": pt, "eta": eta, "phi": phi, "mass": mass, "muon_n": muon_n}


def vectors(events):
    """Lists of records as Lorentz vectors"""
    return ak.with_name(ak.Array(events), "PtEtaPhiMLorentzVector", behavior=vector.behavior)


class EgammaCrossCheckTest(unittest.TestCase):
    """The probes, codes and blinding of the EGamma cross-check of the trigger efficiency"""

    def test_z_probes_allow_an_egamma_lepton_jet_but_no_muon_lepton_jet(self):
        """Z probes: alone (environment 0); with an egamma-type lepton jet away and no lepton jet of
        two or more muons in the event (1); dropped when a muon-type lepton jet is also present"""
        probe = {"pt": 40.0, "eta": 0.0, "phi": 0.0, "mass": 0.1}
        probes = vectors([[probe], [probe], [probe], [probe]])
        ljs = vectors([[], [lj(35, 3.0, 0)], [lj(35, 3.0, 0), lj(50, 1.5, 2)], [lj(45, 0.1, 2)]])
        out = egamma_environment(probes, {"ljs": ljs}, own_lj_allowed=False)
        self.assertEqual(ak.to_list(ak.num(out)), [1, 1, 0, 1])
        self.assertEqual(ak.to_list(out.environment), [[0], [1], [], [0]])

    def test_jpsi_probes_stay_below_the_signal_region_mass(self):
        """J/psi probes with their own muon-type lepton jet and an egamma-type one away: kept below
        m_LJLJ = 150 GeV (m about 98 GeV), dropped above (about 245 GeV), dropped with another
        muon-type lepton jet away from the probe"""
        def event(pt_mu, pt_e, extra=()):
            probe = {"pt": pt_mu, "eta": 0.0, "phi": 0.0, "mass": 3.1}
            return [probe], [lj(pt_mu, 0.0, 2, mass=3.1), lj(pt_e, np.pi, 0)] + list(extra)
        events = [event(60, 40), event(150, 100), event(60, 40, [lj(40, 1.5, 2)])]
        probes = vectors([e[0] for e in events])
        ljs = vectors([e[1] for e in events])
        out = egamma_environment(probes, {"ljs": ljs}, own_lj_allowed=True)
        self.assertEqual(ak.to_list(ak.num(out)), [1, 0, 0])
        self.assertEqual(ak.to_list(out.environment), [[1], [], []])

    def test_no_signal_region_pair_vetoes_2mu2e_and_4mu_pairs_above_150_gev(self):
        """The blinding cut: a 2mu2e or 4mu candidate pair at m_LJLJ >= 150 GeV is dropped, the
        same pair below 150 GeV, two egamma-type lepton jets and an event without a pair are kept"""
        mu_hi, e_hi = lj(150, 0.0, 2, mass=3.1), lj(100, np.pi, 0)
        mu_lo, e_lo = lj(60, 0.0, 2, mass=3.1), lj(40, np.pi, 0)
        pairs = [[mu_hi, e_hi], [mu_lo, e_lo], [mu_hi, lj(100, np.pi, 2, mass=1.0)], [e_hi, e_hi], []]
        candidates = vectors(pairs)
        objs = {"candidate_ljs": candidates,
                "candidate_mu_ljs": candidates[candidates.muon_n >= 2],
                "candidate_egm_ljs": candidates[candidates.muon_n == 0]}
        self.assertEqual(ak.to_list(evt_cut_defs["no signal-region LJ pair"](objs)),
                         [False, True, False, True, True])

    def test_egamma_reference_code_takes_the_first_group_that_fired(self):
        """0 without a reference path; the single-electron group before the double-electron one
        before the photon one; a path the menu lacks counts as not fired"""
        single, double, photon = (paths[0] for _, paths in TRIGGER_EGAMMA_REFERENCE)
        rows = [{single: False, double: False, photon: False}, {single: True, double: True, photon: True},
                {single: False, double: True, photon: True}, {single: False, double: False, photon: True}]
        self.assertEqual(list(egamma_reference_code({"hlt": ak.Array(rows)})), [0, 1, 2, 3])

    def test_l1_code_flags_a_menu_without_the_seeds(self):
        """Dimuon seed only 1, single-muon only 2, both 3; a file whose menu lacks a seed gives 4"""
        seeds = TRIGGER_L1_DIMU + TRIGGER_L1_SINGLE
        rows = [{name: False for name in seeds} for _ in range(4)]
        rows[1][TRIGGER_L1_DIMU[0]] = True
        rows[2][TRIGGER_L1_SINGLE[0]] = True
        rows[3][TRIGGER_L1_DIMU[1]] = rows[3][TRIGGER_L1_SINGLE[1]] = True
        self.assertEqual(list(trigger_l1_code({"l1": ak.Array(rows)})), [0, 1, 2, 3])
        partial = [{TRIGGER_L1_DIMU[0]: True}] * 2
        self.assertEqual(list(trigger_l1_code({"l1": ak.Array(partial)})), [4, 4])

    def test_l1_seeds_are_those_of_the_2018_menu(self):
        """The analysis paths are seeded by three dimuon seeds and a trimuon seed, Mu37_TkMu27 by the
        single-muon seeds, and the two lists share no seed (the 2018 HLT menu)"""
        self.assertEqual(set(TRIGGER_L1_DIMU),
                         {"DoubleMu_12_5", "DoubleMu_15_5_SQ", "DoubleMu_15_7", "TripleMu_5_3_3"})
        self.assertEqual(set(TRIGGER_L1_SINGLE), {"SingleMu22", "SingleMu25"})
        self.assertFalse(set(TRIGGER_L1_DIMU) & set(TRIGGER_L1_SINGLE))

    def test_a_single_muon_seed_alone_is_lost_at_l1(self):
        """An event with a single-muon seed alone counts as lost at L1, not at the HLT, and the
        trigger stages split the events without overlap"""
        flags = [hist.axis.Integer(0, 2, name=name, underflow=False, overflow=False)
                 for name in ("trig_analysis", "l1_dimu", "l1_single", "hlt_nol2match")]
        levels = hist.Hist(*flags, hist.axis.Regular(1, 0, 1, name="mumu_dR"), storage=hist.storage.Weight())
        # (analysis triggers, seed of theirs, single-muon seed, path without the L2-L1 matching, weight)
        for trig, dimu, single, nol2, weight in ((0, 0, 0, 0, 1), (0, 0, 1, 1, 2), (0, 1, 1, 0, 3),
                                                 (0, 1, 0, 1, 4), (1, 1, 1, 0, 10)):
            levels.fill(trig_analysis=trig, l1_dimu=dimu, l1_single=single, hlt_nol2match=nol2,
                        mumu_dR=0.5, weight=weight)
        frac = {name: sysstudy.total_fraction(sysstudy.selection_fraction(levels, sel, "mumu_dR"))[0]
                for name, sel in sysstudy.TRIGGER_STAGES.items()}
        self.assertAlmostEqual(frac["no L1 muon seed"], 1 / 20)
        self.assertAlmostEqual(frac["single-muon seed only"], 2 / 20)
        self.assertAlmostEqual(frac["seed of the analysis triggers, HLT fails"], 7 / 20)
        self.assertAlmostEqual(
            frac["seed of the analysis triggers, HLT fails, passes without the L2-L1 matching"], 4 / 20)
        self.assertAlmostEqual(frac["passes"], 10 / 20)

    def test_exo_d0_effect_puts_both_muons_at_a_bin_edge(self):
        """The EXO-21-006 effect on the triggered events: both muons at the upper (or lower) edge of
        the bin of the largest |d0|, the correction squared and the uncertainty doubled"""
        h = hist.Hist(hist.axis.Integer(0, 2, name="trig_analysis", underflow=False, overflow=False),
                      hist.axis.Variable([0, 10, 100], name="gen_d0"), storage=hist.storage.Weight())
        h.fill(trig_analysis=[1, 1, 1, 0], gen_d0=[5.0, 50.0, 50.0, 50.0])
        factor, unc = sysstudy.exo_d0_effect(h, "upper")
        self.assertAlmostEqual(factor, (0.99 ** 2 + 2 * 0.96 ** 2) / 3)
        self.assertAlmostEqual(unc, (2 * 0.10 + 2 * 2 * 0.35) / 3)
        factor, unc = sysstudy.exo_d0_effect(h, "lower")
        self.assertAlmostEqual(factor, (1.0 + 2 * 0.99 ** 2) / 3)
        self.assertAlmostEqual(unc, (0.0 + 2 * 2 * 0.10) / 3)

    def test_scale_variances_changes_only_the_variances(self):
        """The Z probes of an event with two tags enter twice: their variances are scaled, their
        values kept, and the histogram given is left as it was"""
        h = hist.Hist(hist.axis.Regular(2, 0, 2, name="x"), storage=hist.storage.Weight())
        h.fill(x=[0.5, 0.5, 1.5], weight=[1.0, 2.0, 3.0])
        scaled = sysstudy.scale_variances(h, sysstudy.Z_PAIR_VARIANCE_FACTOR)
        np.testing.assert_allclose(scaled.values(), h.values())
        np.testing.assert_allclose(scaled.variances(), 2 * np.array([5.0, 9.0]))
        np.testing.assert_allclose(h.variances(), [5.0, 9.0])

    def test_committed_trigger_corrections_are_the_adopted_factors(self):
        """The file the limits use holds the factors of trigger_efficiency.md: the 4mu map (0.971 with
        both lepton jets in the barrel, 0.835 with both above |eta| 2.0), the 2mu2e factors by |eta|,
        one without a pair, and the EXO-21-006 rule"""
        import_correctionlib()
        import correctionlib  # pylint: disable=import-outside-toplevel,import-error
        cset = correctionlib.CorrectionSet.from_file(sysstudy.TRIGGER_SF_FILE)
        n = np.array([2, 2, 1, 1, 1, 1, 0])
        a1, a2 = np.array([0.5, 2.2, 0.5, 1.0, 1.5, 2.2, 0.5]), np.array([0.5, 2.2, 0.3, 0.3, 0.3, 0.3, 0.5])
        np.testing.assert_allclose(cset["trigger_sf"].evaluate(n, a1, a2, "nominal"),
                                   [0.971, 0.835, 0.902, 0.728, 0.771, 0.393, 1.0], atol=5e-4)
        for name in ("trigger_dR", "trigger_reference"):
            np.testing.assert_allclose(cset[name].evaluate(n, a1, a2, "nominal"), np.ones(7))
        np.testing.assert_allclose(cset["trigger_displacement"].evaluate(np.array([0.0, 10.0, 100.0]), "nominal"),
                                   np.square([1.0, 0.99, 0.96]))

    def test_run_period_code_follows_the_2018_run_ranges(self):
        """Simulation (run 1) gives 0; the first and last runs of 2018A to 2018D give 1 to 4"""
        runs = [1, 315252, 316995, 316998, 319312, 319313, 320393, 320394, 325273]
        self.assertEqual(list(run_period_code({"run_number": ak.Array(runs)})),
                         [0, 1, 1, 2, 2, 3, 3, 4, 4])

    def test_egamma_object_dr_is_the_farthest_object_from_the_nearer_muon(self):
        """Per probe the largest, over electron and photon trigger objects above 10 GeV, of the
        distance to the nearer of its muons; -1 without such objects"""
        probes = ak.Array([[{"pt": 40.0, "eta": 0.0, "phi": 0.0, "tag_eta": 0.0, "tag_phi": 3.0}]] * 2)
        trig = ak.Array([[{"id": 11, "pt": 35.0, "eta": 0.0, "phi": 0.05},
                          {"id": 22, "pt": 80.0, "eta": 0.0, "phi": 1.5},
                          {"id": 13, "pt": 50.0, "eta": 0.0, "phi": -1.5},
                          {"id": 11, "pt": 5.0, "eta": 0.0, "phi": -1.5}],
                         [{"id": 13, "pt": 50.0, "eta": 0.0, "phi": 1.0}]])
        out = egamma_object_dR({"trigObjs": trig}, slice(None), probes,
                               lambda p: [(p.eta, p.phi), (p.tag_eta, p.tag_phi)])
        np.testing.assert_allclose(ak.to_list(out), [[1.5], [-1.0]])

    def test_keep_only_zeroes_the_events_without_the_reference(self):
        """The spec's "keep" of the EGamma control samples zeroes values and variances of the events
        without the EGamma reference (egamma_ref 0) and leaves the others"""
        h = hist.Hist(hist.axis.Integer(0, 4, name="egamma_ref", underflow=False, overflow=False),
                      hist.axis.Regular(2, 0, 2, name="x"), storage=hist.storage.Weight())
        h.fill(egamma_ref=[0, 0, 1, 3], x=[0.5, 1.5, 0.5, 1.5], weight=[2.0, 2.0, 3.0, 4.0])
        sysstudy.keep_only(h, sysstudy.EGAMMA_REFERENCE)
        self.assertEqual(h.values()[0].tolist(), [0.0, 0.0])
        self.assertEqual(h.variances()[0].tolist(), [0.0, 0.0])
        self.assertEqual(h.values()[1:].sum(), 7.0)
        self.assertIs(sysstudy.keep_only(h, None), h)


    def test_egamma_views_select_the_references(self):
        """The views sum the reference axes: EGamma is any group, each group stands alone, and
        away keeps only the probes with an EGamma trigger object beyond 0.4 (the overflow bin)"""
        h = hist.Hist(hist.axis.Variable([-1, 0, 0.1, 0.4], name="egamma_dR", underflow=False),
                      hist.axis.Integer(0, 4, name="egamma_ref", underflow=False, overflow=False),
                      hist.axis.Integer(0, 2, name="trig_tkmu", underflow=False, overflow=False),
                      hist.axis.Regular(1, 0, 1, name="x"), storage=hist.storage.Weight())
        h.fill(egamma_dR=[-1, 0.05, 0.2, 1.0, 2.0], egamma_ref=[0, 1, 2, 3, 1], trig_tkmu=[1, 0, 1, 1, 0],
               x=[0.5] * 5)
        views = sysstudy.egamma_views(h)
        totals = {name: v.sum().value for name, v in views.items()}
        self.assertEqual(totals, {"no reference": 5, "Mu37_TkMu27": 3, "EGamma": 4,
                                  "EGamma and Mu37_TkMu27": 2, "single electron": 2,
                                  "double electron": 1, "photon": 1})
        away = sysstudy.egamma_views(h, away=sysstudy.EGAMMA_AWAY)
        self.assertEqual(away["EGamma"].sum().value, 2)
        self.assertEqual(away["EGamma and Mu37_TkMu27"].sum().value, 1)

    def test_reference_bias_and_its_uncertainty(self):
        """alpha = eff(pass | given) / eff(pass) from the four disjoint counts, the sidebands
        subtracted, and its uncertainty as the numerical propagation of the four counts"""
        h = hist.Hist(hist.axis.Variable([71, 81, 101, 111], name="m", underflow=False, overflow=False),
                      hist.axis.Integer(0, 2, name="trig_tkmu", underflow=False, overflow=False),
                      hist.axis.Integer(0, 2, name="trig_analysis", underflow=False, overflow=False),
                      storage=hist.storage.Weight())
        # in the peak: given and passing 40, given and failing 10, not given 20 and 30
        for tkmu, passing, n in ((1, 1, 40), (1, 0, 10), (0, 1, 20), (0, 0, 30)):
            h.fill(m=[90.0] * n, trig_tkmu=[tkmu] * n, trig_analysis=[passing] * n)
        # a flat background of 4 failing probes per 10 GeV, given: 8 under the peak
        h.fill(m=[75.0] * 4 + [105.0] * 4 + [90.0] * 8, trig_tkmu=[1] * 16, trig_analysis=[0] * 16)
        spec = {"mass": "m", "peak": (81.0, 101.0), "sidebands": ((71.0, 81.0), (101.0, 111.0))}
        r = sysstudy.reference_bias(h, spec)
        self.assertAlmostEqual(float(r["alpha"]), (40 / 50) / (60 / 100))

        def alpha(p1, f1, p0, f0):
            return (p1 / (p1 + f1)) / ((p1 + p0) / (p1 + f1 + p0 + f0))
        counts = np.array([40.0, 10.0, 20.0, 30.0])
        # the variances: the counts, and for F1 the 8 background probes under the peak and the 8
        # of the sidebands, scaled by k = 1
        variances = counts + np.array([0.0, 16.0, 0.0, 0.0])
        grad = [(alpha(*(counts + 1e-6 * np.eye(4)[i])) - alpha(*counts)) / 1e-6 for i in range(4)]
        self.assertAlmostEqual(float(r["err"]), float(np.sqrt(np.sum(np.square(grad) * variances))), places=5)

    def test_corrected_efficiency_weights_only_the_passing_probes(self):
        """The factor weights the passing probes of each |eta| bin while the denominator stays the
        number of probes, the probes beyond the last |eta| bin are left out, the sidebands are
        subtracted, and a factor of 1 gives integrated_efficiency"""

        def probes(beyond):
            h = hist.Hist(hist.axis.Variable([71, 81, 101, 111], name="m", underflow=False, overflow=False),
                          hist.axis.Variable([0, 1.2, 2.4], name="abseta", underflow=False),
                          hist.axis.Integer(0, 2, name="trig_analysis", underflow=False, overflow=False),
                          storage=hist.storage.Weight())
            rows = [(0.5, 1, 30), (0.5, 0, 10), (1.5, 1, 20), (1.5, 0, 40)] + ([(3.0, 1, 50)] if beyond else [])
            for eta, passing, n in rows:
                h.fill(m=[90.0] * n, abseta=[eta] * n, trig_analysis=[passing] * n)
            # one failing background probe in each sideband: two under the peak at |eta| 0.5
            h.fill(m=[75.0, 105.0], abseta=[0.5, 0.5], trig_analysis=[0, 0])
            return h
        spec = {"mass": "m", "peak": (81.0, 101.0), "sidebands": ((71.0, 81.0), (101.0, 111.0))}
        r = sysstudy.corrected_trigger_efficiency(probes(True), spec, None, [0.5, 1.0], ("abseta",))
        e = (0.5 * 30 + 20) / 98
        self.assertAlmostEqual(r["entries"], 98.0)
        self.assertAlmostEqual(r["eff"], e)
        self.assertAlmostEqual(r["err"], np.sqrt((0.5 - e) ** 2 * 30 + e ** 2 * 12 + (1 - e) ** 2 * 20
                                                 + e ** 2 * 40) / 98)
        ones = sysstudy.corrected_trigger_efficiency(probes(False), spec, None, [1.0, 1.0], ("abseta",))
        eff, err, n = sysstudy.integrated_efficiency(probes(False), spec, passing=sysstudy.TRIGGER_PASS)
        self.assertAlmostEqual(ones["eff"], eff)
        self.assertAlmostEqual(ones["err"], err)
        self.assertAlmostEqual(ones["entries"], n)
        # against the |eta| axis itself: per bin, in the flow=True layout, the overflow empty
        per_bin = sysstudy.corrected_trigger_efficiency(probes(True), spec, "abseta", [0.5, 1.0], ("abseta",))
        np.testing.assert_allclose(per_bin["eff"][:2], [0.5 * 30 / 38, 20 / 60])
        self.assertTrue(np.isnan(per_bin["eff"][2]))
        plain = sysstudy.probe_efficiency(probes(True), spec, "abseta", passing=sysstudy.TRIGGER_PASS)
        unit = sysstudy.corrected_trigger_efficiency(probes(True), spec, "abseta", [1.0, 1.0], ("abseta",))
        np.testing.assert_allclose(unit["eff"][:2], plain["eff"][:2])
        np.testing.assert_allclose(unit["err"][:2], plain["err"][:2])

if __name__ == "__main__":
    unittest.main(verbosity=2)
