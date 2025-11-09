"""
Validation rules configuration for DNA Commons.

This module defines validation rule configurations and presets
for different DNA sequence validation scenarios.
"""

from typing import Dict, Any, Optional
from dataclasses import dataclass


@dataclass
class ValidationRules:
    """Configuration for DNA sequence validation rules."""

    # Basic sequence validation
    gc_content: bool = True
    melting_temperature: bool = True

    # Structural validation
    homopolymer_runs: bool = True
    dinucleotide_repeats: bool = True
    three_prime_stability: bool = True

    # Advanced thermodynamic validation
    hairpin_structures: bool = True
    homodimer_structures: bool = True

    # Quality thresholds
    min_gc: float = 0.45
    max_gc: float = 0.55
    min_tm: float = 55.0
    max_tm: float = 65.0
    max_hairpin_tm: float = 30.0
    max_homodimer_tm: float = 30.0
    max_homopolymer_length: int = 4
    max_dinucleotide_repeats: int = 2

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary format."""
        return {
            'gc_content': self.gc_content,
            'melting_temperature': self.melting_temperature,
            'homopolymer_runs': self.homopolymer_runs,
            'dinucleotide_repeats': self.dinucleotide_repeats,
            'three_prime_stability': self.three_prime_stability,
            'hairpin_structures': self.hairpin_structures,
            'homodimer_structures': self.homodimer_structures,
        }

    def get_thresholds(self) -> Dict[str, float]:
        """Get validation thresholds."""
        return {
            'min_gc': self.min_gc,
            'max_gc': self.max_gc,
            'min_tm': self.min_tm,
            'max_tm': self.max_tm,
            'max_hairpin_tm': self.max_hairpin_tm,
            'max_homodimer_tm': self.max_homodimer_tm,
            'max_homopolymer_length': self.max_homopolymer_length,
            'max_dinucleotide_repeats': self.max_dinucleotide_repeats,
        }


# Predefined validation profiles
VALIDATION_PROFILES = {
    'strict': ValidationRules(
        gc_content=True,
        melting_temperature=True,
        homopolymer_runs=True,
        dinucleotide_repeats=True,
        three_prime_stability=True,
        hairpin_structures=True,
        homodimer_structures=True,
        min_gc=0.45,
        max_gc=0.55,
        min_tm=55.0,
        max_tm=65.0,
        max_hairpin_tm=25.0,
        max_homodimer_tm=25.0,
        max_homopolymer_length=3,
        max_dinucleotide_repeats=2
    ),

    'relaxed': ValidationRules(
        gc_content=True,
        melting_temperature=True,
        homopolymer_runs=True,
        dinucleotide_repeats=False,
        three_prime_stability=False,
        hairpin_structures=True,
        homodimer_structures=False,
        min_gc=0.35,
        max_gc=0.65,
        min_tm=45.0,
        max_tm=75.0,
        max_hairpin_tm=40.0,
        max_homodimer_tm=40.0,
        max_homopolymer_length=5,
        max_dinucleotide_repeats=3
    ),

    'basic': ValidationRules(
        gc_content=True,
        melting_temperature=False,
        homopolymer_runs=True,
        dinucleotide_repeats=False,
        three_prime_stability=False,
        hairpin_structures=False,
        homodimer_structures=False,
        min_gc=0.30,
        max_gc=0.70,
        max_homopolymer_length=6
    )
}


def create_validation_rules(profile: str = 'strict', **overrides) -> ValidationRules:
    """
    Create validation rules from profile with optional overrides.

    Args:
        profile: Name of predefined profile ('strict', 'relaxed', 'basic')
        **overrides: Additional parameters to override

    Returns:
        ValidationRules instance

    Raises:
        ValueError: If profile is not found
    """
    if profile not in VALIDATION_PROFILES:
        raise ValueError(f"Unknown profile: {profile}. Available: {list(VALIDATION_PROFILES.keys())}")

    base_rules = VALIDATION_PROFILES[profile]

    # Create new instance with overrides
    rules_dict = base_rules.__dict__.copy()
    rules_dict.update(overrides)

    return ValidationRules(**rules_dict)


# Export main components
__all__ = [
    'ValidationRules',
    'VALIDATION_PROFILES',
    'create_validation_rules'
]