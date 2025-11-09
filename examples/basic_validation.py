"""
Basic DNA Sequence Validation Example

This example demonstrates how to use DNA Commons validation module
to check DNA sequences for quality and structural issues.
"""

from dna_commons.validation import DNAValidator, ValidationRules, QualityMetrics


def example_basic_validation():
    """Basic sequence validation with default rules."""
    print("=" * 60)
    print("EXAMPLE 1: Basic Validation with Default Rules")
    print("=" * 60)

    # Create validator with default rules
    validator = DNAValidator()

    # Test sequence
    sequence = "ATGCGATCGTAGCTAGCGATCG"
    print(f"\nSequence: {sequence}")
    print(f"Length: {len(sequence)} bp")

    # Validate the sequence
    metrics = validator.validate_sequence(sequence)

    print(f"\nValidation Results:")
    print(f"  Valid: {metrics.is_valid}")
    print(f"  GC Content: {metrics.gc_content:.2%}")
    print(f"  Melting Temperature: {metrics.melting_temperature:.1f}°C")
    print(f"  Has Homopolymers: {metrics.has_homopolymers}")
    if metrics.longest_homopolymer:
        base, length = metrics.longest_homopolymer
        print(f"  Longest Homopolymer: {base} × {length}")
    print(f"  Hairpin Tm: {metrics.hairpin_tm:.1f}°C")
    print(f"  Homodimer Tm: {metrics.homodimer_tm:.1f}°C")


def example_custom_rules():
    """Validation with custom rules."""
    print("\n" + "=" * 60)
    print("EXAMPLE 2: Validation with Custom Rules")
    print("=" * 60)

    # Define custom validation rules
    custom_rules = ValidationRules(
        min_gc=0.45,                    # Minimum 45% GC content
        max_gc=0.65,                    # Maximum 65% GC content
        min_tm=55.0,                    # Minimum Tm of 55°C
        max_tm=75.0,                    # Maximum Tm of 75°C
        max_homopolymer_length=4,       # No more than 4 consecutive identical bases
        hairpin_structures=True,        # Check for hairpin structures
        homodimer_structures=True       # Check for homodimer structures
    )

    # Create validator with custom rules
    validator = DNAValidator(rules=custom_rules)

    # Test sequences
    sequences = [
        ("Good sequence", "CAGGTATCGTATGCAGCTCT"),      # Should pass
        ("Test primer 1", "ACGAAGCAAAGCAAAAGTTC"),
        ("Test primer 2", "TGTCAGCTAGCATGCTCTAT"),
        ("Test primer 3", "GGGGCGTATGGGCAAGCTTT"),
        ("Too high GC", "GCGCGCGCGCGCGCGC"),            # High GC content
        ("Homopolymer", "ATGCAAAAATGCATGC"),            # Has AAAAA homopolymer
        ("Low GC", "ATATATATATATATAT"),                 # Low GC content
    ]

    for name, seq in sequences:
        print(f"\n{name}: {seq}")
        metrics = validator.validate_sequence(seq)
        print(f"  Valid: {metrics.is_valid}")
        print(f"  GC: {metrics.gc_content:.2%}, Tm: {metrics.melting_temperature:.1f}°C")


def example_window_validation():
    """Validate sequence in sliding windows."""
    print("\n" + "=" * 60)
    print("EXAMPLE 3: Sliding Window Validation")
    print("=" * 60)

    validator = DNAValidator()

    # Long sequence to validate in windows
    sequence = "TGTGCTATACCATGTTCGCTACGGATAAGTACCTTGGCATGGCTTTATTGATGCGATCGTAGCTAGCGATCGGCGCGCGCGCGCGCATGCATGC"
    window_size = 20

    print(f"\nSequence: {sequence}")
    print(f"Window size: {window_size} bp\n")

    print("Window-by-window validation:")
    for i in range(0, len(sequence) - window_size + 1, 10):
        window = sequence[i:i + window_size]
        is_valid = validator.validate_window(window)
        status = "✓ PASS" if is_valid else "✗ FAIL"
        print(f"  Position {i:3d}-{i+window_size:3d}: {window} [{status}]")


def example_batch_validation():
    """Validate multiple sequences at once."""
    print("\n" + "=" * 60)
    print("EXAMPLE 4: Batch Sequence Validation")
    print("=" * 60)

    validator = DNAValidator()

    # List of sequences to validate (e.g., primer candidates)
    sequences = {
        "Primer_1": "ATGCGATCGTAGCTAGC",
        "Primer_2": "GCGCGCGCGCGC",
        "Primer_3": "ATATATATATAT",
        "Primer_4": "ATGCGCGCATGC",
        "Primer_5": "AAAAAATGCATGC",
    }

    print("\nValidating primer candidates:\n")

    results = []
    for name, seq in sequences.items():
        metrics = validator.validate_sequence(seq)
        results.append((name, seq, metrics))

    # Display results sorted by quality
    results.sort(key=lambda x: x[2].melting_temperature, reverse=True)

    print(f"{'Name':<12} {'Sequence':<20} {'Valid':<6} {'GC%':<8} {'Tm (°C)'}")
    print("-" * 60)

    for name, seq, metrics in results:
        valid_str = "Yes" if metrics.is_valid else "No"
        print(f"{name:<12} {seq:<20} {valid_str:<6} "
              f"{metrics.gc_content:>5.1%}   {metrics.melting_temperature:>5.1f}")


def main():
    """Run all examples."""
    print("\n")
    print("╔" + "═" * 58 + "╗")
    print("║" + " " * 10 + "DNA Commons - Validation Examples" + " " * 14 + "║")
    print("╚" + "═" * 58 + "╝")

    example_basic_validation()
    example_custom_rules()
    example_window_validation()
    example_batch_validation()

    print("\n" + "=" * 60)
    print("Examples completed successfully!")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    main()
