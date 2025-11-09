"""
Deterministic random number generator for DNA Commons.

This module provides deterministic random number generation for reproducible
DNA sequence generation operations.
"""

import random
from typing import List, Any, Optional


class DeterministicRandom:
    """
    Deterministic random number generator with fallback to system random.

    Provides reproducible random number generation when deterministic mode
    is enabled, or uses system random when disabled.
    """

    def __init__(self, seed: Optional[int] = None, deterministic: bool = True):
        """
        Initialize deterministic random generator.

        Args:
            seed: Random seed for deterministic generation
            deterministic: If True, use deterministic generation; if False, use system random
        """
        self.deterministic = deterministic
        self.seed = seed

        if self.deterministic and seed is not None:
            self._rng = random.Random(seed)
        else:
            self._rng = random.Random()

    def choice(self, sequence: List[Any]) -> Any:
        """
        Choose random element from sequence.

        Args:
            sequence: Sequence to choose from

        Returns:
            Random element from sequence

        Raises:
            IndexError: If sequence is empty
        """
        if not sequence:
            raise IndexError("Cannot choose from empty sequence")

        return self._rng.choice(sequence)

    def shuffle(self, sequence: List[Any]) -> None:
        """
        Shuffle sequence in place.

        Args:
            sequence: List to shuffle in place
        """
        self._rng.shuffle(sequence)

    def sample(self, population: List[Any], k: int) -> List[Any]:
        """
        Choose k unique random elements from population.

        Args:
            population: Population to sample from
            k: Number of elements to sample

        Returns:
            List of k random elements

        Raises:
            ValueError: If k > len(population)
        """
        return self._rng.sample(population, k)

    def randint(self, a: int, b: int) -> int:
        """
        Generate random integer in range [a, b].

        Args:
            a: Lower bound (inclusive)
            b: Upper bound (inclusive)

        Returns:
            Random integer in range [a, b]
        """
        return self._rng.randint(a, b)

    def random(self) -> float:
        """
        Generate random float in range [0.0, 1.0).

        Returns:
            Random float in range [0.0, 1.0)
        """
        return self._rng.random()

    def uniform(self, a: float, b: float) -> float:
        """
        Generate random float in range [a, b].

        Args:
            a: Lower bound
            b: Upper bound

        Returns:
            Random float in range [a, b]
        """
        return self._rng.uniform(a, b)

    def gauss(self, mu: float, sigma: float) -> float:
        """
        Generate random number from Gaussian distribution.

        Args:
            mu: Mean
            sigma: Standard deviation

        Returns:
            Random number from Gaussian distribution
        """
        return self._rng.gauss(mu, sigma)

    def seed_generator(self, new_seed: int) -> None:
        """
        Re-seed the random number generator.

        Args:
            new_seed: New seed value
        """
        self.seed = new_seed
        if self.deterministic:
            self._rng = random.Random(new_seed)
        else:
            self._rng.seed(new_seed)

    def get_state(self) -> tuple:
        """
        Get current state of random number generator.

        Returns:
            Current state tuple
        """
        return self._rng.getstate()

    def set_state(self, state: tuple) -> None:
        """
        Set state of random number generator.

        Args:
            state: State tuple to restore
        """
        self._rng.setstate(state)


# Export main class
__all__ = ['DeterministicRandom']