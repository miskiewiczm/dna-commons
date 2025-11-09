"""
Basic sequence utility functions for DNA Commons.

This module provides fundamental DNA sequence manipulation and validation functions.
"""

import re
from typing import Optional


# DNA complement mapping
DNA_COMPLEMENT = str.maketrans('ATGC', 'TACG')


def validate_dna_sequence(sequence: str) -> bool:
    """
    Validate if sequence contains only valid DNA nucleotides.

    Args:
        sequence: DNA sequence to validate

    Returns:
        True if sequence is valid DNA
    """
    if not sequence:
        return False

    valid_nucleotides = set('ATGC')
    return all(nucleotide.upper() in valid_nucleotides for nucleotide in sequence)


def normalize_dna_sequence(sequence: str) -> str:
    """
    Normalize DNA sequence to uppercase and remove whitespace.

    Args:
        sequence: DNA sequence to normalize

    Returns:
        Normalized DNA sequence

    Raises:
        ValueError: If sequence contains invalid characters
    """
    if not sequence:
        return ""

    # Remove whitespace and convert to uppercase
    normalized = re.sub(r'\s+', '', sequence.upper())

    # Validate sequence
    if not validate_dna_sequence(normalized):
        invalid_chars = set(normalized) - set('ATGC')
        raise ValueError(f"Sequence contains invalid characters: {invalid_chars}")

    return normalized


def complement_sequence(sequence: str) -> str:
    """
    Generate complement of DNA sequence.

    Args:
        sequence: DNA sequence

    Returns:
        Complement sequence (A↔T, G↔C)
    """
    return sequence.upper().translate(DNA_COMPLEMENT)


def reverse_complement(sequence: str) -> str:
    """
    Generate reverse complement of DNA sequence.

    Args:
        sequence: DNA sequence

    Returns:
        Reverse complement sequence
    """
    return complement_sequence(sequence)[::-1]


def format_sequence_for_display(sequence: str, line_length: int = 60, block_size: int = 10) -> str:
    """
    Format DNA sequence for readable display with line numbers.

    Args:
        sequence: DNA sequence to format
        line_length: Number of nucleotides per line
        block_size: Number of nucleotides per block (for spacing)

    Returns:
        Formatted sequence string with line numbers
    """
    if not sequence:
        return ""

    lines = []
    for i in range(0, len(sequence), line_length):
        line_seq = sequence[i:i + line_length]
        line_num = i + 1

        # Add spaces between blocks
        formatted_line = ""
        for j in range(0, len(line_seq), block_size):
            block = line_seq[j:j + block_size]
            formatted_line += block
            if j + block_size < len(line_seq):
                formatted_line += " "

        lines.append(f"{line_num:6}→{formatted_line}")

    return "\n".join(lines)


def split_sequence_into_codons(sequence: str, frame: int = 0) -> list[str]:
    """
    Split DNA sequence into codons (triplets).

    Args:
        sequence: DNA sequence
        frame: Reading frame (0, 1, or 2)

    Returns:
        List of codon strings

    Raises:
        ValueError: If frame is invalid
    """
    if frame not in (0, 1, 2):
        raise ValueError("Frame must be 0, 1, or 2")

    sequence = sequence[frame:]
    codons = []

    for i in range(0, len(sequence) - 2, 3):
        codons.append(sequence[i:i + 3])

    return codons


def find_restriction_sites(sequence: str, restriction_pattern: str) -> list[int]:
    """
    Find restriction enzyme recognition sites in sequence.

    Args:
        sequence: DNA sequence to search
        restriction_pattern: Restriction site pattern (e.g., "GAATTC")

    Returns:
        List of positions where restriction sites are found
    """
    sequence = sequence.upper()
    pattern = restriction_pattern.upper()
    positions = []

    for i in range(len(sequence) - len(pattern) + 1):
        if sequence[i:i + len(pattern)] == pattern:
            positions.append(i)

    return positions


def calculate_molecular_weight(sequence: str, single_strand: bool = True) -> float:
    """
    Calculate approximate molecular weight of DNA sequence.

    Args:
        sequence: DNA sequence
        single_strand: If True, calculate for single strand; if False, for double strand

    Returns:
        Molecular weight in Daltons
    """
    if not sequence:
        return 0.0

    # Average molecular weights per nucleotide (including phosphate backbone)
    nucleotide_weights = {
        'A': 331.2,  # dAMP
        'T': 322.2,  # dTMP
        'G': 347.2,  # dGMP
        'C': 307.2   # dCMP
    }

    sequence = sequence.upper()
    weight = sum(nucleotide_weights.get(base, 0) for base in sequence)

    # Account for 5' triphosphate (add ~160 Da for additional phosphates)
    if len(sequence) > 0:
        weight += 159.0

    # For double strand, multiply by 2 (approximately)
    if not single_strand:
        weight *= 2

    return weight


# Export main functions
__all__ = [
    'validate_dna_sequence',
    'normalize_dna_sequence',
    'complement_sequence',
    'reverse_complement',
    'format_sequence_for_display',
    'split_sequence_into_codons',
    'find_restriction_sites',
    'calculate_molecular_weight'
]