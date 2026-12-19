"""The muon hit-count columns per ntuple format; synthetic records, no files.

    PYTHONPATH=. python tests/test_muon_hit_columns.py
"""

import types
import unittest

import awkward as ak

from sidm.definitions.objects import preLj_objs, with_muon_hit_counts


def muon(pixels, layers, **extra):
    return dict(pt=30.0, eta=0.1, phi=0.0, trkNumPixelHits=pixels, trkNumTrkLayers=layers, **extra)


def exonano_muon(valid_pixels, layers_with_measurement):
    """EXONanoAOD format: the LLPNanoAOD columns are present but never filled"""
    return muon(-1.0, -1.0, numberOfValidPixelHits=valid_pixels,
                trackerLayersWithMeasurement=layers_with_measurement)


def read_muons(muons):
    """The muon collection as the processor builds it from an event record"""
    return preLj_objs["muons"](types.SimpleNamespace(Muon=ak.Array(muons)))


class MuonHitColumns(unittest.TestCase):

    def test_exonano_gets_the_filled_columns(self):
        muons = read_muons([[exonano_muon(4.0, 12.0), exonano_muon(0.0, 0.0)], [],
                            [exonano_muon(2.0, 9.0)]])
        self.assertEqual(muons.trkNumPixelHits.tolist(), [[4.0, 0.0], [], [2.0]])
        self.assertEqual(muons.trkNumTrkLayers.tolist(), [[12.0, 0.0], [], [9.0]])

    def test_exonano_displacement_cut_reads_the_hits(self):
        # "displaced" asks for at most 2 pixel hits on every muon; the unfilled -1 passed all
        muons = read_muons([[exonano_muon(4.0, 12.0)], [exonano_muon(1.0, 7.0)]])
        self.assertEqual((ak.max(muons.trkNumPixelHits, axis=-1) <= 2).tolist(), [False, True])

    def test_llpnanoaod_is_untouched(self):
        records = [[muon(4.0, 12.0), muon(-1.0, -1.0)], [], [muon(0.0, 5.0)]]
        muons = read_muons(records)
        self.assertEqual(muons.fields, ak.Array(records).fields)
        self.assertEqual(muons.tolist(), records)

    def test_format_from_columns_in_an_empty_chunk(self):
        empty = ak.Array([[exonano_muon(3.0, 10.0)]])[:0]
        muons = preLj_objs["muons"](types.SimpleNamespace(Muon=empty))
        self.assertEqual(len(muons), 0)
        self.assertIn("trkNumPixelHits", muons.fields)

    def test_uncut_muons_get_the_filled_columns(self):
        # muonsRaw, the uncut collection the control-sample probes are found in
        events = types.SimpleNamespace(Muon=ak.Array([[exonano_muon(4.0, 12.0)], []]))
        muons = preLj_objs["muonsRaw"](events)
        self.assertEqual(muons.trkNumPixelHits.tolist(), [[4.0], []])
        self.assertEqual(muons.trkNumTrkLayers.tolist(), [[12.0], []])

    def test_nested_matched_muons(self):
        # DSAMuon.matched_muons: events x DSA muons x matched PF muons
        matched = ak.Array([[[exonano_muon(5.0, 13.0), exonano_muon(1.0, 6.0)], []], []])
        self.assertEqual(with_muon_hit_counts(matched).trkNumPixelHits.tolist(), [[[5.0, 1.0], []], []])

    def test_neither_format_raises(self):
        bare = [[dict(pt=30.0, eta=0.1, phi=0.0)]]
        with self.assertRaises(ValueError):
            read_muons(bare)
        without_layers = [[dict(pt=30.0, eta=0.1, phi=0.0, numberOfValidPixelHits=3.0)]]
        with self.assertRaises(ValueError):
            read_muons(without_layers)


if __name__ == "__main__":
    unittest.main()
