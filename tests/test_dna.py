import unittest
from src.main import (
    validate_dna,
    count_nucleotides,
    calculate_gc,
    detect_mutations
)
class TestDNAAnalysis(unittest.TestCase):
    def test_valid_dna(self):
        self.assertTrue(validate_dna("ATGC"))
    def test_invalid_dna(self):
        self.assertFalse(validate_dna("ATGX"))
    def test_nucleotide_count(self):
        result = count_nucleotides("AATTGGCC")
        self.assertEqual(result, {
            "A": 2, "T": 2, "G": 2, "C": 2
        })
    def test_gc_content(self):
        self.assertEqual(calculate_gc("GGCCAA"), 66.66666666666666)
    def test_substitution(self):
        result = detect_mutations("ATGC", "ATAC")
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0]["Type"], "Substitution")
    def test_insertion(self):
        result = detect_mutations("ATGC", "ATGAC")
        self.assertTrue(
            any(m["Type"] == "Insertion" for m in result)
        )
    def test_deletion(self):
        result = detect_mutations("ATGAC", "ATGC")
        self.assertTrue(
            any(m["Type"] == "Deletion" for m in result)
        )
if __name__ == "__main__":
    unittest.main()
