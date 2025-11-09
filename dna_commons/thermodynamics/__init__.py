"""
Thermodynamics module for DNA Commons.

This module provides thermodynamic calculations for DNA sequences,
including melting temperature, hairpin formation, and homodimer analysis.

Main components:
    Primer3Adapter: Unified interface for primer3 calculations
    ThermodynamicParams: Configuration for thermodynamic parameters
    PRIMER3_AVAILABLE: Boolean indicating primer3 availability
"""

from .primer3_adapter import (
    Primer3Adapter,
    ThermodynamicParams,
    PRIMER3_AVAILABLE,
    get_default_adapter
)

__all__ = [
    'Primer3Adapter',
    'ThermodynamicParams',
    'PRIMER3_AVAILABLE',
    'get_default_adapter'
]