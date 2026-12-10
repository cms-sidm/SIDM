"""Synthetic checks of the helpers of the trigger-efficiency histograms
(sidm/studies/systematics/trigger_efficiency.md); no files or dataset access."""

import unittest

import awkward as ak
import numpy as np
from coffea.nanoevents.methods import vector

from sidm.definitions.hists import (TRIGGER_L1_DIMU, TRIGGER_L1_SINGLE, TRIGGER_NOL2MATCH, any_bit,
                                    has_two_lj_muons, levels_present, trigger_gen_displacement,
                                    trigger_lj_muons)
from sidm.definitions.objects import dsa_probe_muons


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


if __name__ == "__main__":
    unittest.main(verbosity=2)
