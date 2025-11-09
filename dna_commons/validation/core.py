"""
Core DNA validation functionality for DNA Commons.

This module provides the main DNAValidator class and QualityMetrics
data structure, combining best features from both project implementations.
"""

from typing import Optional, Dict, Any, Tuple, List
from dataclasses import dataclass
import logging

from ..thermodynamics import Primer3Adapter, ThermodynamicParams
from .rules import ValidationRules

logger = logging.getLogger(__name__)


@dataclass
class QualityMetrics:
    """Comprehensive DNA sequence quality metrics."""

    # Basic properties
    gc_content: float
    melting_temperature: float
    sequence_length: int

    # Structural properties
    has_homopolymers: bool
    has_dinucleotide_repeats: bool
    three_prime_gc_count: int

    # Thermodynamic properties
    hairpin_tm: float
    homodimer_tm: float

    # Overall validation
    is_valid: bool

    # Additional analysis (optional)
    longest_homopolymer: Optional[Tuple[str, int]] = None
    max_dinucleotide_repeat: Optional[Tuple[str, int]] = None

    def to_dict(self, raw: bool = False) -> Dict[str, Any]:
        """
        Convert metrics to dictionary format.

        Args:
            raw: If True, return raw numeric values; if False, format for display

        Returns:
            Dictionary representation of metrics
        """
        if raw:
            return {
                'gc_content_fraction': self.gc_content,
                'melting_temperature_c': self.melting_temperature,
                'sequence_length': self.sequence_length,
                'has_homopolymers': self.has_homopolymers,
                'has_dinucleotide_repeats': self.has_dinucleotide_repeats,
                'three_prime_gc_count': self.three_prime_gc_count,
                'hairpin_tm_c': self.hairpin_tm,
                'homodimer_tm_c': self.homodimer_tm,
                'is_valid': self.is_valid,
                'longest_homopolymer': self.longest_homopolymer,
                'max_dinucleotide_repeat': self.max_dinucleotide_repeat
            }

        return {
            'gc_content': f"{self.gc_content:.2%}",
            'melting_temperature': f"{self.melting_temperature:.1f}°C",
            'sequence_length': self.sequence_length,
            'has_homopolymers': self.has_homopolymers,
            'has_dinucleotide_repeats': self.has_dinucleotide_repeats,
            'three_prime_gc_count': self.three_prime_gc_count,
            'hairpin_tm': f"{self.hairpin_tm:.1f}°C",
            'homodimer_tm': f"{self.homodimer_tm:.1f}°C",
            'is_valid': self.is_valid,
            'longest_homopolymer': self.longest_homopolymer,
            'max_dinucleotide_repeat': self.max_dinucleotide_repeat
        }


class DNAValidator:
    """
    Unified DNA sequence validator for DNA Commons.

    Provides comprehensive validation of DNA sequences including biochemical
    quality checks, structural analysis, and thermodynamic validation.
    Combines features from both dna_encoder and dna_generator.
    """

    def __init__(self, rules: Optional[ValidationRules] = None,
                 thermodynamic_params: Optional[ThermodynamicParams] = None):
        """
        Initialize DNA validator.

        Args:
            rules: Validation rules configuration
            thermodynamic_params: Parameters for thermodynamic calculations
        """
        self.rules = rules or ValidationRules()
        self.primer3_adapter = Primer3Adapter(params=thermodynamic_params)
        logger.debug("Initialized DNAValidator with unified rules")

    def validate_sequence(self, sequence: str) -> QualityMetrics:
        """
        Perform comprehensive validation of DNA sequence.

        Args:
            sequence: DNA sequence to validate

        Returns:
            QualityMetrics with validation results

        Raises:
            ValueError: If sequence is invalid
        """
        if not sequence:
            raise ValueError("Sequence cannot be empty")

        if not self._is_valid_dna_sequence(sequence):
            raise ValueError(f"Sequence contains invalid characters: {sequence}")

        sequence = sequence.upper().strip()

        # Calculate basic properties
        gc_content = self._calculate_gc_content(sequence)
        tm = self._calculate_melting_temperature(sequence)

        # Check structural properties
        has_homopolymers, longest_homopolymer = self._check_homopolymer_runs(sequence)
        has_dinucleotide_repeats, max_dinucleotide = self._check_dinucleotide_repeats(sequence)
        three_prime_gc = self._count_3prime_gc(sequence)

        # Calculate thermodynamic properties
        hairpin_tm = self._calculate_hairpin_tm(sequence)
        homodimer_tm = self._calculate_homodimer_tm(sequence)

        # Determine overall validity
        is_valid = self._determine_overall_validity(
            gc_content, tm, has_homopolymers, has_dinucleotide_repeats,
            three_prime_gc, hairpin_tm, homodimer_tm
        )

        return QualityMetrics(
            gc_content=gc_content,
            melting_temperature=tm,
            sequence_length=len(sequence),
            has_homopolymers=has_homopolymers,
            has_dinucleotide_repeats=has_dinucleotide_repeats,
            three_prime_gc_count=three_prime_gc,
            hairpin_tm=hairpin_tm,
            homodimer_tm=homodimer_tm,
            is_valid=is_valid,
            longest_homopolymer=longest_homopolymer,
            max_dinucleotide_repeat=max_dinucleotide
        )

    def validate_window(self, sequence: str) -> bool:
        """
        Validation for sequence windows during generation.

        Checks all enabled validation rules to ensure windows meet quality criteria.
        This is used during backtracking to ensure each window is valid.

        Args:
            sequence: DNA sequence window to validate

        Returns:
            True if window passes all enabled validation rules
        """
        if not self._is_valid_dna_sequence(sequence):
            return False

        sequence = sequence.upper().strip()

        # Quick structural checks
        if self.rules.homopolymer_runs:
            if not self._check_homopolymer_runs_simple(sequence):
                return False

        if self.rules.gc_content:
            gc_content = self._calculate_gc_content(sequence)
            if not (self.rules.min_gc <= gc_content <= self.rules.max_gc):
                return False

        if self.rules.three_prime_stability:
            if not self._check_3_prime_stability(sequence):
                return False

        # Dinucleotide repeat check
        if self.rules.dinucleotide_repeats:
            has_violations, _ = self._check_dinucleotide_repeats(sequence)
            if has_violations:
                return False

        # Thermodynamic checks (may be slow, but necessary for quality)
        if self.rules.melting_temperature:
            tm = self._calculate_melting_temperature(sequence)
            if not (self.rules.min_tm <= tm <= self.rules.max_tm):
                return False

        if self.rules.hairpin_structures:
            hairpin_tm = self._calculate_hairpin_tm(sequence)
            if hairpin_tm > self.rules.max_hairpin_tm:
                return False

        if self.rules.homodimer_structures:
            homodimer_tm = self._calculate_homodimer_tm(sequence)
            if homodimer_tm > self.rules.max_homodimer_tm:
                return False

        return True

    def _is_valid_dna_sequence(self, sequence: str) -> bool:
        """Check if sequence contains only valid DNA nucleotides."""
        valid_nucleotides = set('ATGC')
        return all(nucleotide.upper() in valid_nucleotides for nucleotide in sequence)

    def _calculate_gc_content(self, sequence: str) -> float:
        """Calculate GC content fraction."""
        if not sequence:
            return 0.0
        return (sequence.count('G') + sequence.count('C')) / len(sequence)

    def _calculate_melting_temperature(self, sequence: str) -> float:
        """Calculate melting temperature using primer3 adapter."""
        return self.primer3_adapter.calculate_tm(sequence)

    def _calculate_hairpin_tm(self, sequence: str) -> float:
        """Calculate hairpin melting temperature."""
        return self.primer3_adapter.calculate_hairpin_tm(sequence)

    def _calculate_homodimer_tm(self, sequence: str) -> float:
        """Calculate homodimer melting temperature."""
        return self.primer3_adapter.calculate_homodimer_tm(sequence)

    def _check_homopolymer_runs(self, sequence: str) -> Tuple[bool, Optional[Tuple[str, int]]]:
        """
        Check for homopolymer runs and find the longest.

        Returns:
            Tuple of (has_violations, longest_homopolymer)
        """
        if len(sequence) < 2:
            return False, None

        max_run_length = 0
        longest_base = ''
        current_run = 1
        current_base = sequence[0]

        for i in range(1, len(sequence)):
            if sequence[i] == current_base:
                current_run += 1
            else:
                if current_run > max_run_length:
                    max_run_length = current_run
                    longest_base = current_base
                current_base = sequence[i]
                current_run = 1

        # Check final run
        if current_run > max_run_length:
            max_run_length = current_run
            longest_base = current_base

        has_violations = max_run_length > self.rules.max_homopolymer_length
        longest_homopolymer = (longest_base, max_run_length) if max_run_length > 1 else None

        return has_violations, longest_homopolymer

    def _check_homopolymer_runs_simple(self, sequence: str) -> bool:
        """Simple homopolymer check for window validation."""
        for base in 'ATGC':
            if base * (self.rules.max_homopolymer_length + 1) in sequence:
                return False
        return True

    def _check_dinucleotide_repeats(self, sequence: str) -> Tuple[bool, Optional[Tuple[str, int]]]:
        """
        Check for dinucleotide repeats and find the maximum.

        Returns:
            Tuple of (has_violations, max_dinucleotide_repeat)
        """
        if len(sequence) < 4:
            return False, None

        max_repeat_count = 1
        max_repeat_dinucleotide = ''

        for i in range(len(sequence) - 1):
            dinucleotide = sequence[i:i+2]
            repeat_count = 1
            j = i + 2

            while j <= len(sequence) - 2 and sequence[j:j+2] == dinucleotide:
                repeat_count += 1
                j += 2

            if repeat_count > max_repeat_count:
                max_repeat_count = repeat_count
                max_repeat_dinucleotide = dinucleotide

        has_violations = max_repeat_count > self.rules.max_dinucleotide_repeats
        max_repeat = (max_repeat_dinucleotide, max_repeat_count) if max_repeat_count > 1 else None

        return has_violations, max_repeat

    def _count_3prime_gc(self, sequence: str) -> int:
        """Count GC nucleotides in last 5 positions (3' end)."""
        if len(sequence) < 5:
            tail = sequence
        else:
            tail = sequence[-5:]
        return tail.count('G') + tail.count('C')

    def _check_3_prime_stability(self, sequence: str) -> bool:
        """Check 3' end stability (max 3 GC in last 5 nucleotides)."""
        return self._count_3prime_gc(sequence) <= 3

    def _determine_overall_validity(self, gc_content: float, tm: float,
                                  has_homopolymers: bool, has_dinucleotide_repeats: bool,
                                  three_prime_gc: int, hairpin_tm: float, homodimer_tm: float) -> bool:
        """Determine if sequence passes all enabled validation rules."""

        if self.rules.gc_content:
            if not (self.rules.min_gc <= gc_content <= self.rules.max_gc):
                return False

        if self.rules.melting_temperature:
            if not (self.rules.min_tm <= tm <= self.rules.max_tm):
                return False

        if self.rules.homopolymer_runs and has_homopolymers:
            return False

        if self.rules.dinucleotide_repeats and has_dinucleotide_repeats:
            return False

        if self.rules.three_prime_stability and three_prime_gc > 3:
            return False

        if self.rules.hairpin_structures and hairpin_tm > self.rules.max_hairpin_tm:
            return False

        if self.rules.homodimer_structures and homodimer_tm > self.rules.max_homodimer_tm:
            return False

        return True


# Export main components
__all__ = ['DNAValidator', 'QualityMetrics']