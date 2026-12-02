import unittest
from Bio.Seq import Seq

from analysis.final_code import clean_sequence, find_complete_orfs


class SequencePipelineTests(unittest.TestCase):
    def test_rna_is_normalized_to_dna(self):
        self.assertEqual(str(clean_sequence(Seq("AUGAAAUAA"))), "ATGAAATAA")

    def test_invalid_symbols_are_rejected(self):
        with self.assertRaises(ValueError):
            clean_sequence(Seq("ATGBZX"))

    def test_empty_sequence_is_rejected(self):
        with self.assertRaises(ValueError):
            clean_sequence(Seq(""))

    def test_complete_orf_is_detected_and_translated(self):
        orfs = find_complete_orfs(Seq("CCCATGAAATAAGGG"))
        self.assertTrue(orfs)
        self.assertEqual(orfs[0]["protein"], "MK")
        self.assertEqual(orfs[0]["frame"], 1)
        self.assertEqual(orfs[0]["start"], 4)
        self.assertEqual(orfs[0]["end"], 12)

    def test_no_complete_orf_returns_empty_list(self):
        self.assertEqual(find_complete_orfs(Seq("CCCCCCCCC")), [])


if __name__ == "__main__":
    unittest.main()
