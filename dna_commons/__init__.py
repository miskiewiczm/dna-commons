"""
DNA Commons - Shared library for DNA analysis and processing.

This library provides common functionality for DNA sequence analysis,
validation, thermodynamic calculations, and sequence generation.

Main modules:
    thermodynamics: Primer3 adapter and thermodynamic calculations
    validation: DNA sequence validation (biochemical, structural)
    sequence: Sequence analysis, statistics, and utilities
    random: Deterministic and pseudo-random number generation

Usage:
    from dna_commons.thermodynamics import Primer3Adapter
    from dna_commons.validation import DNAValidator, ValidationRules
    from dna_commons.sequence import SequenceAnalyzer
"""

__version__ = "0.1.0"
__author__ = "DNA Commons Contributors"
__description__ = "Shared library for DNA analysis and processing"

# Import main components
from .thermodynamics import Primer3Adapter, ThermodynamicParams, PRIMER3_AVAILABLE
from .validation import DNAValidator, QualityMetrics, ValidationRules
from .sequence import SequenceAnalyzer, normalize_dna_sequence
from .random import DeterministicRandom, generate_seed_from_string

__all__ = [
    # Metadata
    '__version__',
    '__author__',
    '__description__',

    # Thermodynamics
    'Primer3Adapter',
    'ThermodynamicParams',
    'PRIMER3_AVAILABLE',

    # Validation
    'DNAValidator',
    'QualityMetrics',
    'ValidationRules',

    # Sequence analysis
    'SequenceAnalyzer',
    'normalize_dna_sequence',

    # Random generation
    'DeterministicRandom',
    'generate_seed_from_string'
]