"""
Statistical analysis functions for DNA sequences.

This module provides advanced statistical analysis capabilities for DNA sequences,
including distribution analysis, complexity metrics, and pattern detection.
"""

from typing import Dict, List, Tuple, Any
import math
from collections import Counter


def calculate_nucleotide_distribution(sequence: str) -> Dict[str, float]:
    """
    Calculate nucleotide frequency distribution.

    Args:
        sequence: DNA sequence

    Returns:
        Dictionary with nucleotide frequencies (A, T, G, C)
    """
    if not sequence:
        return {'A': 0.0, 'T': 0.0, 'G': 0.0, 'C': 0.0}

    sequence = sequence.upper()
    length = len(sequence)

    return {
        'A': sequence.count('A') / length,
        'T': sequence.count('T') / length,
        'G': sequence.count('G') / length,
        'C': sequence.count('C') / length
    }


def find_longest_homopolymer(sequence: str) -> Tuple[str, int, int]:
    """
    Find the longest homopolymer run in sequence.

    Args:
        sequence: DNA sequence

    Returns:
        Tuple of (nucleotide, length, start_position)
    """
    if not sequence:
        return ('', 0, 0)

    sequence = sequence.upper()
    max_length = 0
    max_nucleotide = ''
    max_start = 0

    current_length = 1
    current_nucleotide = sequence[0]
    current_start = 0

    for i in range(1, len(sequence)):
        if sequence[i] == current_nucleotide:
            current_length += 1
        else:
            if current_length > max_length:
                max_length = current_length
                max_nucleotide = current_nucleotide
                max_start = current_start

            current_nucleotide = sequence[i]
            current_length = 1
            current_start = i

    # Check final run
    if current_length > max_length:
        max_length = current_length
        max_nucleotide = current_nucleotide
        max_start = current_start

    return (max_nucleotide, max_length, max_start)


def find_dinucleotide_repeats(sequence: str) -> List[Dict[str, Any]]:
    """
    Find all dinucleotide repeat patterns in sequence.

    Args:
        sequence: DNA sequence

    Returns:
        List of dictionaries with repeat information
    """
    if len(sequence) < 4:
        return []

    sequence = sequence.upper()
    repeats = []

    i = 0
    while i < len(sequence) - 1:
        dinucleotide = sequence[i:i+2]
        repeat_count = 1
        j = i + 2

        # Count consecutive repeats
        while j <= len(sequence) - 2 and sequence[j:j+2] == dinucleotide:
            repeat_count += 1
            j += 2

        if repeat_count > 1:
            repeats.append({
                'dinucleotide': dinucleotide,
                'count': repeat_count,
                'start_position': i,
                'end_position': j - 1,
                'total_length': j - i
            })
            i = j  # Skip past this repeat
        else:
            i += 1

    return repeats


def calculate_complexity_metrics(sequence: str) -> Dict[str, float]:
    """
    Calculate various complexity metrics for DNA sequence.

    Args:
        sequence: DNA sequence

    Returns:
        Dictionary with complexity metrics
    """
    if not sequence:
        return {}

    sequence = sequence.upper()
    length = len(sequence)

    metrics = {}

    # Shannon entropy
    nucleotide_counts = Counter(sequence)
    entropy = 0.0
    for count in nucleotide_counts.values():
        if count > 0:
            prob = count / length
            entropy -= prob * math.log2(prob)
    metrics['shannon_entropy'] = entropy

    # Linguistic complexity (k=2, dinucleotides)
    if length >= 2:
        dinucleotides = [sequence[i:i+2] for i in range(length - 1)]
        unique_dinucleotides = len(set(dinucleotides))
        max_possible_dinucleotides = min(16, length - 1)  # 4^2 = 16 possible dinucleotides
        metrics['complexity_k2'] = unique_dinucleotides / max_possible_dinucleotides if max_possible_dinucleotides > 0 else 0
    else:
        metrics['complexity_k2'] = 0.0

    # Linguistic complexity (k=3, trinucleotides)
    if length >= 3:
        trinucleotides = [sequence[i:i+3] for i in range(length - 2)]
        unique_trinucleotides = len(set(trinucleotides))
        max_possible_trinucleotides = min(64, length - 2)  # 4^3 = 64 possible trinucleotides
        metrics['complexity_k3'] = unique_trinucleotides / max_possible_trinucleotides if max_possible_trinucleotides > 0 else 0
    else:
        metrics['complexity_k3'] = 0.0

    # GC content
    gc_count = sequence.count('G') + sequence.count('C')
    metrics['gc_content'] = gc_count / length

    # AT/GC ratio
    at_count = sequence.count('A') + sequence.count('T')
    metrics['at_gc_ratio'] = at_count / gc_count if gc_count > 0 else float('inf')

    # Purine/Pyrimidine ratio
    purine_count = sequence.count('A') + sequence.count('G')  # Purines
    pyrimidine_count = sequence.count('T') + sequence.count('C')  # Pyrimidines
    metrics['purine_pyrimidine_ratio'] = purine_count / pyrimidine_count if pyrimidine_count > 0 else float('inf')

    return metrics


def calculate_gc_skew(sequence: str, window_size: int = 100) -> List[float]:
    """
    Calculate GC skew along the sequence.

    GC skew = (G - C) / (G + C)

    Args:
        sequence: DNA sequence
        window_size: Size of sliding window

    Returns:
        List of GC skew values for each window
    """
    if len(sequence) < window_size:
        # Calculate for entire sequence
        g_count = sequence.count('G')
        c_count = sequence.count('C')
        if g_count + c_count == 0:
            return [0.0]
        return [(g_count - c_count) / (g_count + c_count)]

    skew_values = []
    for i in range(len(sequence) - window_size + 1):
        window = sequence[i:i + window_size]
        g_count = window.count('G')
        c_count = window.count('C')

        if g_count + c_count == 0:
            skew = 0.0
        else:
            skew = (g_count - c_count) / (g_count + c_count)

        skew_values.append(skew)

    return skew_values


def find_palindromes(sequence: str, min_length: int = 4, max_length: int = 20) -> List[Dict[str, Any]]:
    """
    Find palindromic sequences (potential hairpin-forming regions).

    Args:
        sequence: DNA sequence
        min_length: Minimum palindrome length
        max_length: Maximum palindrome length

    Returns:
        List of dictionaries with palindrome information
    """
    sequence = sequence.upper()
    palindromes = []

    for length in range(min_length, min(max_length + 1, len(sequence) + 1)):
        for i in range(len(sequence) - length + 1):
            subseq = sequence[i:i + length]

            # Check if it's a palindrome (considering DNA complement)
            complement = subseq.translate(str.maketrans('ATGC', 'TACG'))
            if subseq == complement[::-1]:
                palindromes.append({
                    'sequence': subseq,
                    'start_position': i,
                    'end_position': i + length - 1,
                    'length': length
                })

    return palindromes


def calculate_base_composition_bias(sequence: str) -> Dict[str, float]:
    """
    Calculate base composition bias metrics.

    Args:
        sequence: DNA sequence

    Returns:
        Dictionary with bias metrics
    """
    distribution = calculate_nucleotide_distribution(sequence)

    # Expected frequency for random sequence (0.25 each)
    expected = 0.25
    bias_metrics = {}

    for base, observed in distribution.items():
        # Relative bias compared to expected
        bias_metrics[f'{base}_bias'] = (observed - expected) / expected if expected > 0 else 0

    # Overall bias (sum of absolute deviations from expected)
    total_bias = sum(abs(freq - expected) for freq in distribution.values())
    bias_metrics['total_bias'] = total_bias

    # Chi-square test statistic for uniformity
    sequence_length = len(sequence)
    expected_count = sequence_length * expected
    chi_square = sum(((freq * sequence_length) - expected_count) ** 2 / expected_count
                    for freq in distribution.values())
    bias_metrics['chi_square'] = chi_square

    return bias_metrics


# Export main functions
__all__ = [
    'calculate_nucleotide_distribution',
    'find_longest_homopolymer',
    'find_dinucleotide_repeats',
    'calculate_complexity_metrics',
    'calculate_gc_skew',
    'find_palindromes',
    'calculate_base_composition_bias'
]