import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from analyze_p2x_family import (  # noqa: E402
    aligned_residue_pairs,
    confidence_band,
    kabsch_rmsd,
    needleman_wunsch,
    parse_alphafold_pdb,
    region_for_residue,
)


class TestP2XFamilyAnalysis(unittest.TestCase):
    def test_needleman_wunsch_identical_sequences(self):
        aligned_a, aligned_b, score = needleman_wunsch("ACDE", "ACDE")
        self.assertEqual((aligned_a, aligned_b), ("ACDE", "ACDE"))
        self.assertEqual(score, 8)
        self.assertEqual(
            aligned_residue_pairs(aligned_a, aligned_b),
            [(1, 1), (2, 2), (3, 3), (4, 4)],
        )

    def test_needleman_wunsch_introduces_gap(self):
        aligned_a, aligned_b, _ = needleman_wunsch("ACDE", "ACE")
        self.assertEqual(len(aligned_a), len(aligned_b))
        self.assertEqual(aligned_a.replace("-", ""), "ACDE")
        self.assertEqual(aligned_b.replace("-", ""), "ACE")
        self.assertIn("-", aligned_b)

    def test_kabsch_rmsd_rotation_translation_invariant(self):
        target = np.array(
            [[0.0, 0, 0], [1.0, 0, 0], [0, 2.0, 0], [0, 0, 3.0]]
        )
        rotation = np.array(
            [[0.0, -1.0, 0], [1.0, 0, 0], [0, 0, 1.0]]
        )
        mobile = target @ rotation.T + np.array([4.0, -3.0, 2.0])
        self.assertAlmostEqual(kabsch_rmsd(mobile, target), 0.0, places=10)

    def test_region_assignment(self):
        tm_ranges = [(30, 50), (330, 350)]
        self.assertEqual(region_for_residue(1, tm_ranges), "N-terminal")
        self.assertEqual(region_for_residue(40, tm_ranges), "TM1")
        self.assertEqual(region_for_residue(100, tm_ranges), "Extracellular domain")
        self.assertEqual(region_for_residue(340, tm_ranges), "TM2")
        self.assertEqual(region_for_residue(400, tm_ranges), "C-terminal")

    def test_confidence_bands(self):
        self.assertEqual(confidence_band(95), "very_high_>=90")
        self.assertEqual(confidence_band(80), "confident_70_90")
        self.assertEqual(confidence_band(60), "low_50_70")
        self.assertEqual(confidence_band(40), "very_low_<50")

    def test_parse_alphafold_pdb_ca_plddt(self):
        pdb = (
            "ATOM      1  N   MET A   1       0.000   0.000   0.000  1.00 80.00           N\n"
            "ATOM      2  CA  MET A   1       1.000   2.000   3.000  1.00 91.50           C\n"
            "ATOM      3  CA  ALA A   2       4.000   5.000   6.000  1.00 72.25           C\n"
        ).encode()
        numbers, names, coords, plddt = parse_alphafold_pdb(pdb)
        np.testing.assert_array_equal(numbers, [1, 2])
        self.assertEqual(names, ["MET", "ALA"])
        np.testing.assert_allclose(coords[1], [4.0, 5.0, 6.0])
        np.testing.assert_allclose(plddt, [91.50, 72.25])


if __name__ == "__main__":
    unittest.main()
