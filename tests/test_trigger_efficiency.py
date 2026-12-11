"""Synthetic checks of the helpers of the trigger-efficiency histograms and of the trigger
corrections (sidm/studies/systematics/trigger_efficiency.md); no dataset access. The corrections
are checked on a correctionlib file written from a synthetic proposal and on the one in
sidm/data/corrections."""

import tempfile
import unittest
from pathlib import Path

import awkward as ak
import numpy as np
from coffea.nanoevents.methods import vector

from sidm.definitions.hists import (TRIGGER_L1_DIMU, TRIGGER_L1_SINGLE, TRIGGER_NOL2MATCH, any_bit,
                                    has_two_lj_muons, levels_present, trigger_gen_displacement,
                                    trigger_lj_muons, trigger_sf_inputs)
from sidm.definitions.objects import dsa_probe_muons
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

if __name__ == "__main__":
    unittest.main(verbosity=2)
