# DNA Commons

[![Python](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Shared library for DNA sequence analysis, validation, and thermodynamic calculations. Provides foundational tools for bioinformatics applications requiring DNA sequence quality control and analysis.

## Features

- **DNA Sequence Validation**: Comprehensive validation including GC content, melting temperature, secondary structures, and homopolymer runs
- **Thermodynamic Calculations**: Integration with Primer3 for accurate Tm calculations, hairpin detection, and homodimer analysis (with graceful fallback)
- **Sequence Analysis**: Statistical analysis and utilities for DNA sequences
- **Deterministic Random Number Generation**: Reproducible sequence generation with seed-based randomization

## Installation

```bash
pip install dna-commons
```

For development:

```bash
git clone https://github.com/miskiewiczm/dna-commons.git
cd dna-commons
pip install -e .[dev]
```

## Quick Start

### Basic Validation

```python
from dna_commons.validation import DNAValidator, ValidationRules

# Create validator with default rules
validator = DNAValidator()

# Validate a sequence
sequence = "ATGCATGCTAGCTAGC"
is_valid, metrics = validator.validate_sequence(sequence)

if is_valid:
    print(f"Sequence is valid. GC content: {metrics.gc_content:.2%}")
else:
    print("Sequence failed validation")
```

### Thermodynamic Calculations

```python
from dna_commons.thermodynamics import Primer3Adapter

# Initialize adapter (uses Primer3 if available, falls back to simple calculation)
adapter = Primer3Adapter()

# Calculate melting temperature
sequence = "ATGCATGCTAGCTAGC"
tm = adapter.calculate_tm(sequence)
print(f"Melting temperature: {tm:.1f}°C")

# Check for hairpin structures
hairpin_tm = adapter.calculate_hairpin(sequence)
if hairpin_tm > 0:
    print(f"Warning: Hairpin detected with Tm = {hairpin_tm:.1f}°C")
```

### Sequence Analysis

```python
from dna_commons.sequence import SequenceAnalyzer

analyzer = SequenceAnalyzer()

sequence = "ATGCATGCTAGCTAGC"
stats = analyzer.analyze(sequence)

print(f"Length: {stats['length']}")
print(f"GC content: {stats['gc_content']:.2%}")
print(f"Complexity: {stats['complexity']:.2f}")
```

## Module Overview

### `dna_commons.validation`

- `DNAValidator`: Main validation class
- `ValidationRules`: Configurable validation parameters
- `QualityMetrics`: Sequence quality metrics container

### `dna_commons.thermodynamics`

- `Primer3Adapter`: Thermodynamic calculations using Primer3
- Graceful fallback when Primer3 is unavailable

### `dna_commons.sequence`

- `SequenceAnalyzer`: Statistical analysis of DNA sequences
- Utility functions for sequence manipulation

### `dna_commons.random`

- `DeterministicRandom`: Seed-based random number generation
- Ensures reproducibility in sequence generation

## Requirements

- Python 3.8+
- primer3-py >= 2.0.0 (optional, with graceful fallback)

## Configuration

### Thermodynamic Parameters

By default, DNA Commons uses standard thermodynamic parameters from `dna_commons/thermodynamics/default_params.json`. You can override these parameters by creating a user configuration file:

**User config**: `~/.dna_commons/thermodynamic_params.json`

Example user configuration:

```json
{
  "mv_conc": 75.0,
  "dv_conc": 3.0,
  "dntp_conc": 0.4
}
```

Only specified parameters will be overridden; others will use library defaults.

**Programmatic configuration**:

```python
from dna_commons.thermodynamics import ThermodynamicParams, Primer3Adapter

# Option 1: Use defaults (library + user overrides)
adapter = Primer3Adapter()

# Option 2: Custom parameters
params = ThermodynamicParams(mv_conc=100.0, dv_conc=2.0, dntp_conc=0.3,
                            dna_conc=75.0, temp_c=25.0)
adapter = Primer3Adapter(params=params)

# Option 3: Load from dictionary
config = {"mv_conc": 100.0, "dv_conc": 2.0}
params = ThermodynamicParams.from_dict(config)
adapter = Primer3Adapter(params=params)
```

## Documentation

For detailed documentation, see the docstrings in each module:

```python
from dna_commons.validation import DNAValidator
help(DNAValidator)
```

## Testing

Run tests with pytest:

```bash
pytest tests/
```

With coverage:

```bash
pytest --cov=dna_commons --cov-report=html
```

## Examples

See the `examples/` directory for more detailed usage examples:

- `basic_validation.py` - Basic sequence validation
- `thermodynamic_calculations.py` - Tm and secondary structure calculations
- `sequence_analysis.py` - Statistical sequence analysis

## Citation

If you use this library in your research, please cite:

```bibtex
@software{dna_commons,
  author = {},
  title = {DNA Commons: Library for DNA Sequence Analysis and Validation},
  year = {2025},
  url = {https://github.com/miskiewiczm/dna-commons}
}
```

## License

MIT License - see [LICENSE](LICENSE) file for details.

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## Author

<!-- TODO: Add author information -->
