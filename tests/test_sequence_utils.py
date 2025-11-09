"""Tests for sequence utilities."""

import unittest
from dna_commons.sequence.utils import (
    reverse_complement,
    validate_dna_sequence,
    normalize_dna_sequence,
    complement_sequence,
    format_sequence_for_display,
    split_sequence_into_codons,
    find_restriction_sites,
    calculate_molecular_weight
)


class TestSequenceUtils(unittest.TestCase):
    """Tests for sequence utility functions."""

    def test_reverse_complement(self):
        """Test reverse complement function."""
        # Basic test
        self.assertEqual(reverse_complement("ATGC"), "GCAT")
        self.assertEqual(reverse_complement("AAAA"), "TTTT")
        self.assertEqual(reverse_complement("TTTT"), "AAAA")
        self.assertEqual(reverse_complement("GCGC"), "GCGC")

        # Palindrome
        self.assertEqual(reverse_complement("GAATTC"), "GAATTC")

    def test_reverse_complement_empty(self):
        """Test reverse complement with empty sequence."""
        self.assertEqual(reverse_complement(""), "")

    def test_complement_sequence(self):
        """Test complement sequence function."""
        self.assertEqual(complement_sequence("ATGC"), "TACG")
        self.assertEqual(complement_sequence("AAAA"), "TTTT")
        self.assertEqual(complement_sequence("GCGC"), "CGCG")

    def test_normalize_dna_sequence(self):
        """Test sequence normalization."""
        # Lowercase to uppercase
        self.assertEqual(normalize_dna_sequence("atgc"), "ATGC")

        # Remove whitespace
        self.assertEqual(normalize_dna_sequence("AT GC"), "ATGC")
        self.assertEqual(normalize_dna_sequence("AT\nGC"), "ATGC")

    def test_normalize_invalid_sequence(self):
        """Test normalization with invalid characters."""
        with self.assertRaises(ValueError):
            normalize_dna_sequence("ATGCX")

    def test_validate_dna_sequence_valid(self):
        """Test validation of valid DNA sequences."""
        self.assertTrue(validate_dna_sequence("ATGC"))
        self.assertTrue(validate_dna_sequence("AAAA"))
        self.assertTrue(validate_dna_sequence("atgc"))  # Lowercase
        self.assertTrue(validate_dna_sequence("AtGc"))  # Mixed case

    def test_validate_dna_sequence_invalid(self):
        """Test validation of invalid DNA sequences."""
        self.assertFalse(validate_dna_sequence("ATGCX"))
        self.assertFalse(validate_dna_sequence("123"))
        self.assertFalse(validate_dna_sequence("ATGC-"))
        self.assertFalse(validate_dna_sequence(""))

    def test_split_sequence_into_codons(self):
        """Test codon splitting."""
        # Frame 0
        codons = split_sequence_into_codons("ATGCATGCA", frame=0)
        self.assertEqual(codons, ["ATG", "CAT", "GCA"])

        # Frame 1
        codons = split_sequence_into_codons("ATGCATGCA", frame=1)
        self.assertEqual(codons, ["TGC", "ATG"])

    def test_split_sequence_invalid_frame(self):
        """Test invalid frame parameter."""
        with self.assertRaises(ValueError):
            split_sequence_into_codons("ATGC", frame=3)

    def test_find_restriction_sites(self):
        """Test restriction site finding."""
        # EcoRI site (GAATTC)
        sequence = "ATGGAATTCGCAT"
        sites = find_restriction_sites(sequence, "GAATTC")
        self.assertEqual(len(sites), 1)
        self.assertEqual(sites[0], 3)

        # Multiple sites
        sequence = "GAATTCATGAATTC"
        sites = find_restriction_sites(sequence, "GAATTC")
        self.assertEqual(len(sites), 2)

        # No sites
        sites = find_restriction_sites("ATGCAT", "GAATTC")
        self.assertEqual(len(sites), 0)

    def test_calculate_molecular_weight(self):
        """Test molecular weight calculation."""
        # Single strand
        weight = calculate_molecular_weight("ATGC", single_strand=True)
        self.assertGreater(weight, 0)
        self.assertIsInstance(weight, float)

        # Double strand should be roughly 2x single strand
        weight_single = calculate_molecular_weight("ATGC", single_strand=True)
        weight_double = calculate_molecular_weight("ATGC", single_strand=False)
        self.assertGreater(weight_double, weight_single)

    def test_calculate_molecular_weight_empty(self):
        """Test molecular weight with empty sequence."""
        weight = calculate_molecular_weight("")
        self.assertEqual(weight, 0.0)

    def test_format_sequence_for_display(self):
        """Test sequence formatting for display."""
        sequence = "ATGC" * 20  # 80 nucleotides
        formatted = format_sequence_for_display(sequence, line_length=60)

        # Should have multiple lines
        lines = formatted.split("\n")
        self.assertGreater(len(lines), 1)

        # Empty sequence
        formatted_empty = format_sequence_for_display("")
        self.assertEqual(formatted_empty, "")


if __name__ == '__main__':
    unittest.main()
