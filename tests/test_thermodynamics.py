"""Tests for thermodynamics module."""

import unittest
from dna_commons.thermodynamics import Primer3Adapter, ThermodynamicParams


class TestThermodynamicParams(unittest.TestCase):
    """Tests for ThermodynamicParams class."""

    def test_default_parameters(self):
        """Test default parameter values loaded from config."""
        params = ThermodynamicParams.load_default()
        self.assertEqual(params.mv_conc, 50.0)
        self.assertEqual(params.dv_conc, 4.0)
        self.assertEqual(params.dntp_conc, 0.5)
        self.assertEqual(params.dna_conc, 50.0)
        self.assertEqual(params.temp_c, 37.0)

    def test_custom_parameters(self):
        """Test custom parameter values."""
        params = ThermodynamicParams(
            mv_conc=100.0,
            dv_conc=2.0,
            dntp_conc=0.4,
            dna_conc=25.0,
            temp_c=25.0
        )
        self.assertEqual(params.mv_conc, 100.0)
        self.assertEqual(params.dv_conc, 2.0)
        self.assertEqual(params.dntp_conc, 0.4)
        self.assertEqual(params.dna_conc, 25.0)
        self.assertEqual(params.temp_c, 25.0)

    def test_to_primer3_dict(self):
        """Test conversion to primer3 dictionary."""
        params = ThermodynamicParams(mv_conc=75.0, dv_conc=4.0, dntp_conc=0.5,
                                     dna_conc=50.0, temp_c=30.0)
        params_dict = params.to_primer3_dict()

        self.assertIsInstance(params_dict, dict)
        self.assertEqual(params_dict['mv_conc'], 75.0)
        # Note: temp_c is NOT included in primer3_dict (not used by calc_tm)
        self.assertNotIn('temp_c', params_dict)
        self.assertIn('dv_conc', params_dict)
        self.assertIn('dntp_conc', params_dict)
        self.assertIn('dna_conc', params_dict)


class TestPrimer3Adapter(unittest.TestCase):
    """Tests for Primer3Adapter class."""

    def setUp(self):
        """Set up test fixtures."""
        self.adapter = Primer3Adapter()
        self.test_sequence = "ATGCGATCGTAGCTAGC"

    def test_initialization(self):
        """Test adapter initialization."""
        self.assertIsNotNone(self.adapter)
        self.assertIsInstance(self.adapter, Primer3Adapter)

    def test_initialization_with_params(self):
        """Test adapter initialization with custom parameters."""
        params = ThermodynamicParams(mv_conc=100.0, dv_conc=2.0, dntp_conc=0.3,
                                     dna_conc=75.0, temp_c=25.0)
        adapter = Primer3Adapter(params=params)
        self.assertIsNotNone(adapter)

    def test_calculate_tm_returns_float(self):
        """Test that Tm calculation returns a float."""
        tm = self.adapter.calculate_tm(self.test_sequence)
        self.assertIsInstance(tm, float)
        self.assertGreater(tm, 0)

    def test_calculate_tm_different_sequences(self):
        """Test Tm calculation for different sequences."""
        # AT-rich sequence (lower Tm)
        at_rich = "ATATATAT"
        tm_at = self.adapter.calculate_tm(at_rich)

        # GC-rich sequence (higher Tm)
        gc_rich = "GCGCGCGC"
        tm_gc = self.adapter.calculate_tm(gc_rich)

        # GC-rich should have higher Tm
        self.assertGreater(tm_gc, tm_at)

    def test_calculate_tm_length_dependency(self):
        """Test that longer sequences generally have higher Tm."""
        short = "ATGC"
        long = "ATGC" * 5

        tm_short = self.adapter.calculate_tm(short)
        tm_long = self.adapter.calculate_tm(long)

        self.assertGreater(tm_long, tm_short)

    def test_calculate_hairpin_tm(self):
        """Test hairpin Tm calculation."""
        hairpin_tm = self.adapter.calculate_hairpin_tm(self.test_sequence)
        self.assertIsInstance(hairpin_tm, float)
        self.assertGreaterEqual(hairpin_tm, 0)

    def test_calculate_hairpin_tm_palindrome(self):
        """Test hairpin calculation with palindromic sequence."""
        # Palindromic sequence more likely to form hairpin
        palindrome = "ATCGATCGATCGATCG"
        hairpin_tm = self.adapter.calculate_hairpin_tm(palindrome)
        self.assertIsInstance(hairpin_tm, float)

    def test_calculate_homodimer_tm(self):
        """Test homodimer Tm calculation."""
        homodimer_tm = self.adapter.calculate_homodimer_tm(self.test_sequence)
        self.assertIsInstance(homodimer_tm, float)
        self.assertGreaterEqual(homodimer_tm, 0)

    def test_empty_sequence(self):
        """Test behavior with empty sequence."""
        # Empty sequences may return a Tm (possibly 0 or negative in fallback)
        tm = self.adapter.calculate_tm("")
        self.assertIsInstance(tm, float)

    def test_short_sequence(self):
        """Test behavior with very short sequence."""
        short = "AT"
        tm = self.adapter.calculate_tm(short)
        self.assertIsInstance(tm, float)
        # Very short sequences may have negative Tm in some calculations

    def test_long_sequence(self):
        """Test behavior with long sequence."""
        long_seq = "ATGC" * 50  # 200 bp
        tm = self.adapter.calculate_tm(long_seq)
        self.assertIsInstance(tm, float)
        self.assertGreater(tm, 50)  # Should be high for long sequence

    def test_parameter_effects(self):
        """Test that different parameters affect Tm calculation."""
        sequence = "ATGCATGC"

        # Low salt
        params_low_salt = ThermodynamicParams(mv_conc=10.0, dv_conc=4.0, dntp_conc=0.5,
                                              dna_conc=50.0, temp_c=37.0)
        adapter_low = Primer3Adapter(params=params_low_salt)
        tm_low = adapter_low.calculate_tm(sequence)

        # High salt
        params_high_salt = ThermodynamicParams(mv_conc=200.0, dv_conc=4.0, dntp_conc=0.5,
                                               dna_conc=50.0, temp_c=37.0)
        adapter_high = Primer3Adapter(params=params_high_salt)
        tm_high = adapter_high.calculate_tm(sequence)

        # Higher salt concentration should increase Tm
        self.assertGreaterEqual(tm_high, tm_low)


if __name__ == '__main__':
    unittest.main()
