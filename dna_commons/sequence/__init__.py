"""
Sequence analysis module for DNA Commons.

This module provides utilities for DNA sequence analysis, statistics,
and manipulation operations.

Main components:
    SequenceAnalyzer: Main analysis class with comprehensive statistics
    sequence_utils: Basic sequence manipulation functions
    statistics: Advanced statistical analysis functions
"""

from .analyzer import SequenceAnalyzer
from .utils import (
    validate_dna_sequence,
    normalize_dna_sequence,
    format_sequence_for_display,
    complement_sequence,
    reverse_complement
)
from .statistics import (
    calculate_nucleotide_distribution,
    find_longest_homopolymer,
    find_dinucleotide_repeats,
    calculate_complexity_metrics
)

__all__ = [
    'SequenceAnalyzer',
    'validate_dna_sequence',
    'normalize_dna_sequence',
    'format_sequence_for_display',
    'complement_sequence',
    'reverse_complement',
    'calculate_nucleotide_distribution',
    'find_longest_homopolymer',
    'find_dinucleotide_repeats',
    'calculate_complexity_metrics'
]