"""The photon VID bitmap read in the layout of each era; synthetic bitmaps, no files.

    PYTHONPATH=. python tests/test_photon_vid_bitmap.py
"""

import types
import unittest

import awkward as ak

from sidm.definitions.cuts import obj_cut_defs, custom_cutbased_skipped, check_custom_cutbased_skipped
from sidm.tools import utilities

ALL_PASS = sum(0b01 << 2*slot for slot in range(7))


def failing_only(slot):
    """A bitmap that passes every cut but the one at this slot (bits 2*slot, 2*slot+1)"""
    return ALL_PASS & ~(0b11 << 2*slot)


def custom_cutbased(bitmaps, year):
    """'Custom Cutbased' on photons read from events of this year"""
    events = types.SimpleNamespace(metadata={"year": year})
    photons = types.SimpleNamespace(vidNestedWPBitmap=ak.Array(bitmaps), _events=lambda: events)
    return obj_cut_defs["photons"]["Custom Cutbased"]({"photons": photons})


class CustomCutbased(unittest.TestCase):

    def slots_skipped(self, year):
        """The bitmap slots whose failure 'Custom Cutbased' ignores in this year"""
        passed = custom_cutbased([[failing_only(slot) for slot in range(7)]], year)
        return {slot for slot, ok in enumerate(passed[0].tolist()) if ok}

    def test_run2_skips_sieie_and_photon_isolation(self):
        # Fall17V2: sieie at bits 6-7, photon isolation at bits 12-13
        for year in ("2016", "2017", "2018"):
            self.assertEqual(self.slots_skipped(year), {3, 6})

    def test_run3_skips_sieie_and_ecal_cluster_isolation(self):
        # RunIIIWinter22V1: sieie at bits 4-5, ECAL-cluster isolation at bits 10-11
        for year in ("2022", "2022EE", "2023", "2023BPix", "2024"):
            self.assertEqual(self.slots_skipped(year), {2, 5})

    def test_run3_requires_hoe_and_hcal_cluster_isolation(self):
        # H/E (bits 6-7) and HCAL-cluster isolation (bits 12-13): the 2018 positions skipped them
        passed = custom_cutbased([[failing_only(3), failing_only(6), ALL_PASS]], "2024")
        self.assertEqual(passed.tolist(), [[False, False, True]])

    def test_jagged_and_empty_events(self):
        passed = custom_cutbased([[ALL_PASS, 0], [], [failing_only(2)]], "2024")
        self.assertEqual(passed.tolist(), [[True, False], [], [True]])
        no_events = ak.Array([[ALL_PASS]])[:0]
        self.assertEqual(len(custom_cutbased(no_events, "2018")), 0)

    def test_unknown_year_raises(self):
        for year in ("2019", "2021", "Run3", ""):
            with self.assertRaises(ValueError):
                custom_cutbased([[ALL_PASS]], year)

    def test_skip_list_is_checked_before_any_cut(self):
        """Inside the cut a ValueError would be reported and skipped, letting every photon pass"""
        check_custom_cutbased_skipped(custom_cutbased_skipped)
        run2, run3 = custom_cutbased_skipped["Run2"], custom_cutbased_skipped["Run3"]
        for bad in ({"Run2": run2, "Run3": run2},          # Run 2 names in the Run 3 layout
                    {"Run2": run2},                         # an era missing
                    {"Run2": run2, "Run3": run3[:1] * 2}):  # one cut named twice
            with self.assertRaises(ValueError, msg=bad):
                check_custom_cutbased_skipped(bad)


class Decoder(unittest.TestCase):

    def test_array_decode_equals_per_photon_decode(self):
        # every 14-bit bitmap, in both layouts, with the skips of 'Custom Cutbased' and with others
        bitmaps = list(range(1 << 14))
        jagged = ak.unflatten(ak.Array(bitmaps), [0] + [1 << 13, 1 << 13] + [0])
        for era, cuts in utilities.photon_vid_cuts.items():
            for var1, var2 in ((cuts[2], cuts[3]), (cuts[3], cuts[6]), (cuts[0], cuts[5])):
                expected = [utilities.select_numbersPhoton(b, var1, var2, era) for b in bitmaps]
                got = utilities.returnBitMapTArrayPhoton(jagged, var1, var2, era)
                self.assertEqual(ak.flatten(got).tolist(), expected, (era, var1, var2))
                self.assertEqual(ak.num(got).tolist(), ak.num(jagged).tolist())

    def test_skipped_name_outside_the_layout_raises(self):
        # a Run 2 name read against the Run 3 layout would otherwise skip nothing
        with self.assertRaises(ValueError):
            utilities.returnBitMapTArrayPhoton(ak.Array([[ALL_PASS]]), "PhoFull5x5SigmaIEtaIEtaCut",
                                               "PhoIsoWithEALinScalingCut", "Run3")

    def test_skipped_names_are_checked_in_a_chunk_without_events(self):
        no_events = ak.Array([[ALL_PASS]])[:0]
        with self.assertRaises(ValueError):
            utilities.returnBitMapTArrayPhoton(no_events, "PhoFull5x5SigmaIEtaIEtaCut",
                                               "PhoIsoWithEALinScalingCut", "Run3")


if __name__ == "__main__":
    unittest.main()
