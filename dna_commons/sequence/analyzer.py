"""
Main sequence analyzer class for DNA Commons.

This module provides the SequenceAnalyzer class that combines all sequence
analysis functionalities into a single, easy-to-use interface.
"""

from typing import Dict, List, Any, Optional
import logging

from .utils import validate_dna_sequence, normalize_dna_sequence
from .statistics import (
    calculate_nucleotide_distribution,
    find_longest_homopolymer,
    find_dinucleotide_repeats,
    calculate_complexity_metrics,
    calculate_gc_skew,
    find_palindromes,
    calculate_base_composition_bias
)

logger = logging.getLogger(__name__)


class SequenceAnalyzer:
    """
    Comprehensive DNA sequence analyzer.

    Provides a unified interface for all sequence analysis operations,
    combining statistical analysis, pattern detection, and quality metrics.
    """

    def __init__(self):
        """Initialize the sequence analyzer."""
        logger.debug("Initialized SequenceAnalyzer")

    def analyze_sequence(self, sequence: str, detailed: bool = True) -> Dict[str, Any]:
        """
        Perform comprehensive analysis of DNA sequence.

        Args:
            sequence: DNA sequence to analyze
            detailed: If True, include all analysis; if False, basic analysis only

        Returns:
            Dictionary with comprehensive analysis results

        Raises:
            ValueError: If sequence is invalid
        """
        if not sequence:
            raise ValueError("Sequence cannot be empty")

        # Normalize and validate
        try:
            normalized_sequence = normalize_dna_sequence(sequence)
        except ValueError as e:
            raise ValueError(f"Invalid DNA sequence: {e}")

        analysis = {
            'sequence_length': len(normalized_sequence),
            'original_sequence': sequence,
            'normalized_sequence': normalized_sequence
        }

        # Basic analysis
        analysis.update(self._basic_analysis(normalized_sequence))

        if detailed:
            # Detailed analysis
            analysis.update(self._detailed_analysis(normalized_sequence))

        return analysis

    def _basic_analysis(self, sequence: str) -> Dict[str, Any]:
        """Perform basic sequence analysis."""
        results = {}

        # Nucleotide distribution
        results['nucleotide_distribution'] = calculate_nucleotide_distribution(sequence)

        # GC content
        gc_content = (sequence.count('G') + sequence.count('C')) / len(sequence)
        results['gc_content'] = gc_content

        # Basic complexity
        complexity_metrics = calculate_complexity_metrics(sequence)
        results['shannon_entropy'] = complexity_metrics.get('shannon_entropy', 0.0)
        results['complexity_k2'] = complexity_metrics.get('complexity_k2', 0.0)

        # Longest homopolymer
        longest_homopolymer = find_longest_homopolymer(sequence)
        results['longest_homopolymer'] = {
            'nucleotide': longest_homopolymer[0],
            'length': longest_homopolymer[1],
            'position': longest_homopolymer[2]
        } if longest_homopolymer[1] > 0 else None

        return results

    def _detailed_analysis(self, sequence: str) -> Dict[str, Any]:
        """Perform detailed sequence analysis."""
        results = {}

        # Complete complexity metrics
        results['complexity_metrics'] = calculate_complexity_metrics(sequence)

        # Dinucleotide repeats
        dinucleotide_repeats = find_dinucleotide_repeats(sequence)
        results['dinucleotide_repeats'] = dinucleotide_repeats
        results['has_dinucleotide_repeats'] = len(dinucleotide_repeats) > 0

        # Base composition bias
        results['composition_bias'] = calculate_base_composition_bias(sequence)

        # GC skew analysis (if sequence is long enough)
        if len(sequence) >= 50:
            window_size = min(100, len(sequence) // 5)
            results['gc_skew'] = calculate_gc_skew(sequence, window_size)
        else:
            results['gc_skew'] = calculate_gc_skew(sequence, len(sequence))

        # Palindrome detection
        palindromes = find_palindromes(sequence, min_length=4, max_length=12)
        results['palindromes'] = palindromes
        results['palindrome_count'] = len(palindromes)

        # Pattern analysis
        results['patterns'] = self._analyze_patterns(sequence)

        return results

    def _analyze_patterns(self, sequence: str) -> Dict[str, Any]:
        """Analyze sequence patterns and motifs."""
        patterns = {}

        # CpG sites (methylation targets)
        cpg_sites = []
        for i in range(len(sequence) - 1):
            if sequence[i:i+2] == 'CG':
                cpg_sites.append(i)
        patterns['cpg_sites'] = cpg_sites
        patterns['cpg_count'] = len(cpg_sites)

        # Restriction enzyme sites (common ones)
        common_restriction_sites = {
            'EcoRI': 'GAATTC',
            'BamHI': 'GGATCC',
            'HindIII': 'AAGCTT',
            'PstI': 'CTGCAG',
            'SalI': 'GTCGAC'
        }

        restriction_sites = {}
        for enzyme, site in common_restriction_sites.items():
            positions = []
            for i in range(len(sequence) - len(site) + 1):
                if sequence[i:i+len(site)] == site:
                    positions.append(i)
            if positions:
                restriction_sites[enzyme] = {
                    'site': site,
                    'positions': positions,
                    'count': len(positions)
                }

        patterns['restriction_sites'] = restriction_sites

        # Tandem repeats (simple detection)
        tandem_repeats = self._find_tandem_repeats(sequence)
        patterns['tandem_repeats'] = tandem_repeats

        return patterns

    def _find_tandem_repeats(self, sequence: str, min_unit_length: int = 2,
                           max_unit_length: int = 6, min_repeats: int = 2) -> List[Dict[str, Any]]:
        """Find tandem repeat patterns in sequence."""
        repeats = []

        for unit_length in range(min_unit_length, min(max_unit_length + 1, len(sequence) // 2 + 1)):
            for i in range(len(sequence) - unit_length + 1):
                unit = sequence[i:i+unit_length]
                repeat_count = 1
                j = i + unit_length

                # Count consecutive repeats
                while j + unit_length <= len(sequence) and sequence[j:j+unit_length] == unit:
                    repeat_count += 1
                    j += unit_length

                if repeat_count >= min_repeats:
                    # Check if this repeat overlaps with existing ones
                    overlaps = False
                    for existing in repeats:
                        if (i < existing['end_position'] and
                            j > existing['start_position']):
                            overlaps = True
                            break

                    if not overlaps:
                        repeats.append({
                            'unit': unit,
                            'unit_length': unit_length,
                            'repeat_count': repeat_count,
                            'start_position': i,
                            'end_position': j - 1,
                            'total_length': j - i
                        })

        # Sort by position
        repeats.sort(key=lambda x: x['start_position'])
        return repeats

    def quick_stats(self, sequence: str) -> Dict[str, Any]:
        """
        Get quick basic statistics for sequence.

        Args:
            sequence: DNA sequence

        Returns:
            Dictionary with basic statistics
        """
        if not validate_dna_sequence(sequence):
            raise ValueError("Invalid DNA sequence")

        sequence = sequence.upper()
        length = len(sequence)

        if length == 0:
            return {}

        # Quick calculations
        a_count = sequence.count('A')
        t_count = sequence.count('T')
        g_count = sequence.count('G')
        c_count = sequence.count('C')

        return {
            'length': length,
            'nucleotide_counts': {
                'A': a_count,
                'T': t_count,
                'G': g_count,
                'C': c_count
            },
            'gc_content': (g_count + c_count) / length,
            'at_content': (a_count + t_count) / length,
            'purine_content': (a_count + g_count) / length,  # A, G
            'pyrimidine_content': (t_count + c_count) / length  # T, C
        }

    def compare_sequences(self, seq1: str, seq2: str) -> Dict[str, Any]:
        """
        Compare two sequences and return similarity metrics.

        Args:
            seq1: First DNA sequence
            seq2: Second DNA sequence

        Returns:
            Dictionary with comparison metrics
        """
        # Normalize sequences
        seq1 = normalize_dna_sequence(seq1)
        seq2 = normalize_dna_sequence(seq2)

        comparison = {
            'sequence1_length': len(seq1),
            'sequence2_length': len(seq2),
            'length_difference': abs(len(seq1) - len(seq2))
        }

        # Basic identity calculation
        min_length = min(len(seq1), len(seq2))
        if min_length > 0:
            matches = sum(1 for i in range(min_length) if seq1[i] == seq2[i])
            comparison['identity_percentage'] = (matches / min_length) * 100
            comparison['matches'] = matches
            comparison['mismatches'] = min_length - matches
        else:
            comparison['identity_percentage'] = 0.0
            comparison['matches'] = 0
            comparison['mismatches'] = 0

        # GC content comparison
        gc1 = (seq1.count('G') + seq1.count('C')) / len(seq1) if seq1 else 0
        gc2 = (seq2.count('G') + seq2.count('C')) / len(seq2) if seq2 else 0
        comparison['gc_content_difference'] = abs(gc1 - gc2)

        return comparison


# Export main class
__all__ = ['SequenceAnalyzer']