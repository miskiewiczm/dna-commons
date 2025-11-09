"""
Basic tests for DNA Commons library.

This module contains basic smoke tests to verify that the main components
of the DNA Commons library are working correctly.
"""

import unittest
import sys
import os

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from dna_commons.thermodynamics import Primer3Adapter, ThermodynamicParams
from dna_commons.validation import DNAValidator, ValidationRules
from dna_commons.sequence import SequenceAnalyzer


class TestDNACommons(unittest.TestCase):
    """Basic functionality tests for DNA Commons."""

    def setUp(self):
        """Set up test fixtures."""
        self.test_sequence = "ATGCGATCGTAGCTAGCGATCG"
        self.adapter = Primer3Adapter()
        self.validator = DNAValidator()
        self.analyzer = SequenceAnalyzer()

    def test_primer3_adapter_basic(self):
        """Test basic Primer3Adapter functionality."""
        # Test initialization
        self.assertIsInstance(self.adapter, Primer3Adapter)

        # Test Tm calculation (should work with or without primer3)
        tm = self.adapter.calculate_tm(self.test_sequence)
        self.assertIsInstance(tm, float)
        self.assertGreater(tm, 0)

        # Test hairpin calculation
        hairpin_tm = self.adapter.calculate_hairpin_tm(self.test_sequence)
        self.assertIsInstance(hairpin_tm, float)
        self.assertGreaterEqual(hairpin_tm, 0)

        # Test homodimer calculation
        homodimer_tm = self.adapter.calculate_homodimer_tm(self.test_sequence)
        self.assertIsInstance(homodimer_tm, float)
        self.assertGreaterEqual(homodimer_tm, 0)

    def test_thermodynamic_params(self):
        """Test ThermodynamicParams functionality."""
        params = ThermodynamicParams.load_default()
        self.assertEqual(params.mv_conc, 50.0)
        self.assertEqual(params.dv_conc, 4.0)

        # Test custom parameters
        custom_params = ThermodynamicParams(mv_conc=100.0, dv_conc=4.0, dntp_conc=0.5,
                                           dna_conc=50.0, temp_c=25.0)
        self.assertEqual(custom_params.mv_conc, 100.0)
        self.assertEqual(custom_params.temp_c, 25.0)

        # Test conversion to dict
        params_dict = params.to_primer3_dict()
        self.assertIn('mv_conc', params_dict)
        self.assertIn('dv_conc', params_dict)

    def test_validator_basic(self):
        """Test basic DNAValidator functionality."""
        # Test validation
        metrics = self.validator.validate_sequence(self.test_sequence)

        self.assertIsInstance(metrics.gc_content, float)
        self.assertIsInstance(metrics.melting_temperature, float)
        self.assertIsInstance(metrics.is_valid, bool)

        # Test window validation
        is_valid_window = self.validator.validate_window(self.test_sequence[:10])
        self.assertIsInstance(is_valid_window, bool)

    def test_validation_rules(self):
        """Test ValidationRules functionality."""
        rules = ValidationRules()
        self.assertTrue(rules.gc_content)
        self.assertTrue(rules.melting_temperature)

        # Test custom rules
        custom_rules = ValidationRules(gc_content=False, max_homopolymer_length=6)
        self.assertFalse(custom_rules.gc_content)
        self.assertEqual(custom_rules.max_homopolymer_length, 6)

    def test_sequence_analyzer_basic(self):
        """Test basic SequenceAnalyzer functionality."""
        # Test basic analysis
        analysis = self.analyzer.analyze_sequence(self.test_sequence, detailed=False)

        self.assertIn('sequence_length', analysis)
        self.assertIn('gc_content', analysis)
        self.assertIn('nucleotide_distribution', analysis)
        self.assertEqual(analysis['sequence_length'], len(self.test_sequence))

        # Test quick stats
        stats = self.analyzer.quick_stats(self.test_sequence)
        self.assertIn('length', stats)
        self.assertIn('gc_content', stats)
        self.assertIn('nucleotide_counts', stats)

    def test_sequence_analyzer_detailed(self):
        """Test detailed SequenceAnalyzer functionality."""
        analysis = self.analyzer.analyze_sequence(self.test_sequence, detailed=True)

        self.assertIn('complexity_metrics', analysis)
        self.assertIn('dinucleotide_repeats', analysis)
        self.assertIn('composition_bias', analysis)
        self.assertIn('patterns', analysis)

    def test_sequence_comparison(self):
        """Test sequence comparison functionality."""
        seq1 = "ATGCGATCG"
        seq2 = "ATGCGATCG"  # Identical
        seq3 = "ATGCGAACG"  # Similar

        # Test identical sequences
        comparison1 = self.analyzer.compare_sequences(seq1, seq2)
        self.assertEqual(comparison1['identity_percentage'], 100.0)

        # Test similar sequences
        comparison2 = self.analyzer.compare_sequences(seq1, seq3)
        self.assertLess(comparison2['identity_percentage'], 100.0)
        self.assertGreater(comparison2['identity_percentage'], 0.0)

    def test_invalid_sequences(self):
        """Test handling of invalid sequences."""
        # Test empty sequence
        with self.assertRaises(ValueError):
            self.validator.validate_sequence("")

        # Test invalid characters
        with self.assertRaises(ValueError):
            self.validator.validate_sequence("ATGCXYZ")

        # Test analyzer with invalid sequence
        with self.assertRaises(ValueError):
            self.analyzer.analyze_sequence("INVALID")

    def test_integration(self):
        """Test integration between components."""
        # Create components with custom parameters
        params = ThermodynamicParams(mv_conc=75.0, dv_conc=4.0, dntp_conc=0.5,
                                     dna_conc=50.0, temp_c=37.0)
        rules = ValidationRules(min_gc=0.4, max_gc=0.6)

        adapter = Primer3Adapter(params=params)
        validator = DNAValidator(rules=rules, thermodynamic_params=params)
        analyzer = SequenceAnalyzer()

        # Test sequence
        test_seq = "ATGCGCGCATGCGCGC"  # 75% GC content

        # Test adapter
        tm = adapter.calculate_tm(test_seq)
        self.assertGreater(tm, 0)

        # Test validator
        metrics = validator.validate_sequence(test_seq)
        self.assertGreater(metrics.gc_content, 0.7)  # High GC

        # Test analyzer
        analysis = analyzer.analyze_sequence(test_seq)
        self.assertEqual(analysis['sequence_length'], len(test_seq))


if __name__ == '__main__':
    unittest.main()