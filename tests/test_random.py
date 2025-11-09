"""Tests for random module."""

import unittest
from dna_commons.random import DeterministicRandom
from dna_commons.random.seeding import (
    generate_seed_from_string,
    generate_seed_from_params,
    generate_seed_from_sequence_properties,
    generate_seed_from_config
)


class TestDeterministicRandom(unittest.TestCase):
    """Tests for DeterministicRandom class."""

    def test_initialization_with_seed(self):
        """Test initialization with explicit seed."""
        rng = DeterministicRandom(seed=12345)
        self.assertIsNotNone(rng)

    def test_initialization_without_seed(self):
        """Test initialization without seed (auto-generated)."""
        rng = DeterministicRandom()
        self.assertIsNotNone(rng)

    def test_reproducibility(self):
        """Test that same seed produces same sequence."""
        seed = 42
        rng1 = DeterministicRandom(seed=seed)
        rng2 = DeterministicRandom(seed=seed)

        # Generate same sequence of random numbers
        for _ in range(100):
            self.assertEqual(rng1.random(), rng2.random())

    def test_different_seeds_produce_different_sequences(self):
        """Test that different seeds produce different sequences."""
        rng1 = DeterministicRandom(seed=1)
        rng2 = DeterministicRandom(seed=2)

        # Should be highly unlikely to match
        matches = sum(1 for _ in range(100) if rng1.random() == rng2.random())
        self.assertLess(matches, 5)  # Allow for some rare collisions

    def test_random_range(self):
        """Test that random() returns values in [0, 1)."""
        rng = DeterministicRandom(seed=123)
        for _ in range(1000):
            value = rng.random()
            self.assertGreaterEqual(value, 0.0)
            self.assertLess(value, 1.0)

    def test_randint(self):
        """Test randint method."""
        rng = DeterministicRandom(seed=456)
        for _ in range(100):
            value = rng.randint(0, 10)
            self.assertGreaterEqual(value, 0)
            self.assertLessEqual(value, 10)
            self.assertIsInstance(value, int)

    def test_choice(self):
        """Test choice method."""
        rng = DeterministicRandom(seed=789)
        choices = ['A', 'T', 'G', 'C']
        for _ in range(100):
            value = rng.choice(choices)
            self.assertIn(value, choices)

    def test_shuffle(self):
        """Test shuffle method."""
        rng = DeterministicRandom(seed=111)
        original = list(range(10))
        shuffled = original.copy()
        rng.shuffle(shuffled)

        # Same elements, likely different order
        self.assertEqual(sorted(shuffled), sorted(original))
        # Very unlikely to be in same order
        self.assertNotEqual(shuffled, original)

    def test_sample(self):
        """Test sample method."""
        rng = DeterministicRandom(seed=222)
        population = list(range(100))
        sample = rng.sample(population, 10)

        self.assertEqual(len(sample), 10)
        self.assertEqual(len(set(sample)), 10)  # No duplicates
        for item in sample:
            self.assertIn(item, population)


class TestSeeding(unittest.TestCase):
    """Tests for seeding utilities."""

    def test_generate_seed_from_string_reproducible(self):
        """Test that generate_seed_from_string with same inputs produces same output."""
        seed1 = generate_seed_from_string("test_key")
        seed2 = generate_seed_from_string("test_key")
        self.assertEqual(seed1, seed2)

    def test_generate_seed_from_string_different_keys(self):
        """Test that different keys produce different seeds."""
        seed1 = generate_seed_from_string("key1")
        seed2 = generate_seed_from_string("key2")
        self.assertNotEqual(seed1, seed2)

    def test_generate_seed_from_string_with_additional_data(self):
        """Test seed generation with additional data."""
        seed1 = generate_seed_from_string("test", "data1")
        seed2 = generate_seed_from_string("test", "data2")
        self.assertNotEqual(seed1, seed2)

        # Same combined data should produce same seed
        seed3 = generate_seed_from_string("test", "data1")
        self.assertEqual(seed1, seed3)

    def test_generate_seed_from_params(self):
        """Test seed generation from parameters."""
        seed = generate_seed_from_params("ATGC", target_length=100, gc_target=0.5)
        self.assertIsInstance(seed, int)
        self.assertGreater(seed, 0)

    def test_generate_seed_from_params_reproducible(self):
        """Test that same parameters produce same seed."""
        seed1 = generate_seed_from_params("ATGC", target_length=100)
        seed2 = generate_seed_from_params("ATGC", target_length=100)
        self.assertEqual(seed1, seed2)

    def test_generate_seed_from_sequence_properties(self):
        """Test seed generation from sequence properties."""
        sequence = "ATGCATGC"
        seed = generate_seed_from_sequence_properties(sequence)
        self.assertIsInstance(seed, int)

        # Same sequence should produce same seed
        seed2 = generate_seed_from_sequence_properties(sequence)
        self.assertEqual(seed, seed2)

    def test_generate_seed_from_sequence_properties_empty(self):
        """Test seed generation from empty sequence."""
        seed = generate_seed_from_sequence_properties("")
        self.assertEqual(seed, 0)

    def test_generate_seed_from_config(self):
        """Test seed generation from configuration dictionary."""
        config = {"param1": "value1", "param2": 42}
        seed = generate_seed_from_config(config)
        self.assertIsInstance(seed, int)

        # Same config should produce same seed
        seed2 = generate_seed_from_config(config)
        self.assertEqual(seed, seed2)

    def test_generate_seed_from_config_order_independent(self):
        """Test that config dict order doesn't matter."""
        config1 = {"a": 1, "b": 2}
        config2 = {"b": 2, "a": 1}

        seed1 = generate_seed_from_config(config1)
        seed2 = generate_seed_from_config(config2)

        # Should be the same regardless of order
        self.assertEqual(seed1, seed2)


if __name__ == '__main__':
    unittest.main()
