"""
Seed generation utilities for DNA Commons.

This module provides utilities for generating deterministic seeds
from various input parameters.
"""

import hashlib
from typing import Optional


def generate_seed_from_string(text: str, additional_data: str = "") -> int:
    """
    Generate deterministic seed from string data.

    Args:
        text: Primary text to generate seed from
        additional_data: Additional data to include in seed generation

    Returns:
        Deterministic integer seed
    """
    # Combine text and additional data
    combined_text = f"{text}{additional_data}"

    # Generate hash
    hash_obj = hashlib.sha256(combined_text.encode('utf-8'))
    hash_hex = hash_obj.hexdigest()

    # Convert to integer seed (use first 8 hex chars for 32-bit int)
    seed = int(hash_hex[:8], 16)

    return seed


def generate_seed_from_params(initial_sequence: str,
                             target_length: Optional[int] = None,
                             gc_target: Optional[float] = None,
                             additional_params: Optional[str] = None) -> int:
    """
    Generate deterministic seed from generation parameters.

    Args:
        initial_sequence: Initial DNA sequence
        target_length: Target sequence length
        gc_target: Target GC content
        additional_params: Additional parameter string

    Returns:
        Deterministic integer seed
    """
    # Build parameter string
    param_parts = [initial_sequence]

    if target_length is not None:
        param_parts.append(f"len_{target_length}")

    if gc_target is not None:
        param_parts.append(f"gc_{gc_target:.3f}")

    if additional_params:
        param_parts.append(additional_params)

    combined_params = "_".join(param_parts)

    return generate_seed_from_string(combined_params)


def generate_seed_from_sequence_properties(sequence: str) -> int:
    """
    Generate seed based on sequence properties.

    Args:
        sequence: DNA sequence

    Returns:
        Seed based on sequence characteristics
    """
    if not sequence:
        return 0

    sequence = sequence.upper()

    # Calculate basic properties
    length = len(sequence)
    gc_count = sequence.count('G') + sequence.count('C')
    at_count = sequence.count('A') + sequence.count('T')

    # Create property string
    properties = f"len_{length}_gc_{gc_count}_at_{at_count}_seq_{sequence[:10]}"

    return generate_seed_from_string(properties)


def generate_seed_from_config(config_dict: dict) -> int:
    """
    Generate seed from configuration dictionary.

    Args:
        config_dict: Configuration parameters

    Returns:
        Deterministic seed from configuration
    """
    # Sort keys for consistent ordering
    sorted_items = sorted(config_dict.items())

    # Create config string
    config_string = "_".join(f"{key}_{value}" for key, value in sorted_items)

    return generate_seed_from_string(config_string)


# Export main functions
__all__ = [
    'generate_seed_from_string',
    'generate_seed_from_params',
    'generate_seed_from_sequence_properties',
    'generate_seed_from_config'
]