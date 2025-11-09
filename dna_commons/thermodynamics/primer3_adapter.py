"""
Unified Primer3 adapter for DNA Commons.

This module provides a centralized interface for all primer3-related calculations,
eliminating code duplication and providing consistent fallback mechanisms.
Combines best features from both dna_encoder and dna_generator.
"""

from typing import Optional, Dict, Any, Tuple
from dataclasses import dataclass
import logging
import math

logger = logging.getLogger(__name__)

# Try to import primer3, handle gracefully if not available
try:
    import primer3  # type: ignore
    PRIMER3_AVAILABLE = True
    PRIMER3_IMPORT_ERROR = None
except Exception as e:
    primer3 = None  # type: ignore
    PRIMER3_AVAILABLE = False
    PRIMER3_IMPORT_ERROR = e
    logger.debug(f"primer3 not available: {e}")


@dataclass
class ThermodynamicParams:
    """
    Container for thermodynamic calculation parameters.

    Parameters are loaded from JSON config files:
    1. Library defaults: dna_commons/thermodynamics/default_params.json
    2. User overrides: ~/.dna_commons/thermodynamic_params.json (optional)
    """
    mv_conc: float      # Monovalent ion concentration [mM]
    dv_conc: float      # Divalent ion concentration [mM]
    dntp_conc: float    # dNTP concentration [mM]
    dna_conc: float     # DNA concentration [nM]
    temp_c: float       # Temperature [°C]

    def to_primer3_dict(self) -> Dict[str, float]:
        """Convert to primer3 parameter dictionary."""
        return {
            'mv_conc': self.mv_conc,
            'dv_conc': self.dv_conc,
            'dntp_conc': self.dntp_conc,
            'dna_conc': self.dna_conc
            # Note: temp_c is not used in calc_tm
        }

    @classmethod
    def from_dict(cls, config: Dict[str, float]) -> 'ThermodynamicParams':
        """
        Create ThermodynamicParams from dictionary.

        Args:
            config: Dictionary with parameter values

        Returns:
            ThermodynamicParams instance
        """
        # Filter to only valid fields
        valid_fields = cls.__dataclass_fields__.keys()
        filtered_config = {k: v for k, v in config.items() if k in valid_fields}
        return cls(**filtered_config)

    @classmethod
    def load_default(cls) -> 'ThermodynamicParams':
        """
        Load parameters from config files.

        Order of precedence:
        1. User config: ~/.dna_commons/thermodynamic_params.json (if exists)
        2. Library defaults: dna_commons/thermodynamics/default_params.json

        User config values override library defaults.

        Returns:
            ThermodynamicParams loaded from config files
        """
        import json
        from pathlib import Path

        # Load library defaults (always exists, shipped with package)
        library_config_path = Path(__file__).parent / 'default_params.json'

        try:
            with open(library_config_path) as f:
                params = json.load(f)
        except Exception as e:
            logger.error(f"Failed to load library config from {library_config_path}: {e}")
            raise RuntimeError("Cannot load library default parameters") from e

        # Try to load user overrides (optional)
        user_config_path = Path.home() / '.dna_commons' / 'thermodynamic_params.json'

        if user_config_path.exists():
            try:
                with open(user_config_path) as f:
                    user_params = json.load(f)
                params.update(user_params)  # User values override defaults
                logger.info(f"Loaded user thermodynamic parameters from {user_config_path}")
            except Exception as e:
                logger.warning(f"Failed to load user config from {user_config_path}: {e}, using library defaults")

        return cls.from_dict(params)


class Primer3Adapter:
    """
    Unified adapter for primer3 library operations.

    Provides consistent interface for thermodynamic calculations with
    automatic fallback when primer3 is not available. Combines features
    from both project implementations.
    """

    def __init__(self, params: Optional[ThermodynamicParams] = None, config: Optional[Any] = None):
        """
        Initialize the Primer3 adapter.

        Args:
            params: Thermodynamic parameters for calculations. If not provided,
                   loads from config files (library defaults + user overrides).
            config: Optional configuration object (for backward compatibility)
        """
        self.available = PRIMER3_AVAILABLE
        self.params = params or ThermodynamicParams.load_default()
        self.config = config  # For backward compatibility
        self._tm_cache: Dict[str, float] = {}

        if not self.available:
            logger.warning("Primer3 not available - using fallback calculations")

    def is_available(self) -> bool:
        """Check if primer3 library is available."""
        return self.available

    def get_primer3_params(self) -> Dict[str, float]:
        """Get primer3 parameters from config or defaults."""
        return self.params.to_primer3_dict()

    def calculate_tm(self, sequence: str, params: Optional[Dict[str, float]] = None) -> float:
        """
        Calculate melting temperature of sequence.

        Args:
            sequence: DNA sequence
            params: Optional primer3 parameters override

        Returns:
            Melting temperature in Celsius
        """
        if not sequence:
            return 0.0

        sequence = sequence.upper().strip()

        # Check cache first
        cache_key = f"tm_{sequence}_{hash(str(params or self.params))}"
        if cache_key in self._tm_cache:
            return self._tm_cache[cache_key]

        if self.available and primer3 is not None:
            try:
                calc_params = params or self.get_primer3_params()
                tm = primer3.calc_tm(sequence, **calc_params)
                self._tm_cache[cache_key] = tm
                return tm
            except Exception as e:
                logger.warning(f"Primer3 Tm calculation failed: {e}, using fallback")
                return self._fallback_tm_calculation(sequence)
        else:
            return self._fallback_tm_calculation(sequence)

    def calculate_hairpin_tm(self, sequence: str) -> float:
        """
        Calculate Tm for potential hairpin structures.

        Args:
            sequence: DNA sequence (will be limited to 60 bp)

        Returns:
            Hairpin melting temperature in Celsius
        """
        if not sequence:
            return 0.0

        # Limit sequence length for hairpin calculation
        sequence = sequence.upper().strip()[:60]

        if self.available and primer3 is not None:
            try:
                params = self.get_primer3_params()
                result = primer3.calc_hairpin(sequence, **params)
                return result.tm if hasattr(result, 'tm') else 0.0
            except Exception as e:
                logger.warning(f"Primer3 hairpin calculation failed: {e}, using fallback")
                return self._fallback_hairpin_calculation(sequence)
        else:
            return self._fallback_hairpin_calculation(sequence)

    def calculate_homodimer_tm(self, sequence: str) -> float:
        """
        Calculate Tm for potential homodimer structures.

        Args:
            sequence: DNA sequence (will be limited to 60 bp)

        Returns:
            Homodimer melting temperature in Celsius
        """
        if not sequence:
            return 0.0

        # Limit sequence length for homodimer calculation
        sequence = sequence.upper().strip()[:60]

        if self.available and primer3 is not None:
            try:
                params = self.get_primer3_params()
                result = primer3.calc_homodimer(sequence, **params)
                return result.tm if hasattr(result, 'tm') else 0.0
            except Exception as e:
                logger.warning(f"Primer3 homodimer calculation failed: {e}, using fallback")
                return self._fallback_homodimer_calculation(sequence)
        else:
            return self._fallback_homodimer_calculation(sequence)

    def _fallback_tm_calculation(self, sequence: str) -> float:
        """
        Fallback melting temperature calculation using nearest-neighbor approximation.

        Args:
            sequence: DNA sequence

        Returns:
            Estimated melting temperature in Celsius
        """
        if len(sequence) < 2:
            return 0.0

        # Wallace rule for short sequences
        if len(sequence) <= 20:
            at_count = sequence.count('A') + sequence.count('T')
            gc_count = sequence.count('G') + sequence.count('C')
            return 2.0 * at_count + 4.0 * gc_count

        # More sophisticated calculation for longer sequences
        gc_content = (sequence.count('G') + sequence.count('C')) / len(sequence)

        # Basic formula with salt correction
        tm = 81.5 + 41.0 * gc_content - 675.0 / len(sequence)

        # Salt correction (approximate)
        salt_correction = 16.6 * math.log10(self.params.mv_conc / 1000.0)

        return max(0.0, tm + salt_correction)

    def _fallback_hairpin_calculation(self, sequence: str) -> float:
        """
        Fallback hairpin Tm calculation.

        Estimates hairpin stability based on sequence length and GC content.
        """
        if len(sequence) < 4:
            return 0.0

        # Simple heuristic: shorter sequences and higher GC content = more stable hairpins
        gc_content = (sequence.count('G') + sequence.count('C')) / len(sequence)

        # Estimate based on sequence properties
        base_tm = self._fallback_tm_calculation(sequence)

        # Hairpins are generally less stable than duplexes
        hairpin_penalty = 15.0 + (len(sequence) - 10) * 0.5

        return max(0.0, base_tm - hairpin_penalty + gc_content * 10.0)

    def _fallback_homodimer_calculation(self, sequence: str) -> float:
        """
        Fallback homodimer Tm calculation.

        Estimates homodimer stability based on complementarity and GC content.
        """
        if len(sequence) < 2:
            return 0.0

        # Simple heuristic for homodimer formation
        gc_content = (sequence.count('G') + sequence.count('C')) / len(sequence)

        # Estimate based on partial complementarity
        base_tm = self._fallback_tm_calculation(sequence)

        # Homodimers typically have lower stability than perfect duplexes
        homodimer_penalty = 20.0 + len(sequence) * 0.3

        return max(0.0, base_tm - homodimer_penalty + gc_content * 8.0)

    def clear_cache(self) -> None:
        """Clear the Tm calculation cache."""
        self._tm_cache.clear()


# Global adapter instance for backward compatibility
_default_adapter: Optional[Primer3Adapter] = None


def get_default_adapter(config: Optional[Any] = None) -> Primer3Adapter:
    """
    Get default Primer3Adapter instance.

    Args:
        config: Optional configuration object

    Returns:
        Default Primer3Adapter instance
    """
    global _default_adapter
    if _default_adapter is None:
        _default_adapter = Primer3Adapter(config=config)
    return _default_adapter


def set_default_params(params: ThermodynamicParams) -> None:
    """
    Set default thermodynamic parameters.

    Args:
        params: New default parameters
    """
    global _default_adapter
    _default_adapter = Primer3Adapter(params=params)


# Export main components
__all__ = [
    'Primer3Adapter',
    'ThermodynamicParams',
    'PRIMER3_AVAILABLE',
    'PRIMER3_IMPORT_ERROR',
    'get_default_adapter',
    'set_default_params'
]