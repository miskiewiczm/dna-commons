"""
Thermodynamic Calculations Example

This example demonstrates how to use DNA Commons thermodynamics module
for calculating melting temperatures and detecting secondary structures.
"""

from dna_commons.thermodynamics import Primer3Adapter, ThermodynamicParams


def example_basic_tm_calculation():
    """Basic melting temperature calculation."""
    print("=" * 60)
    print("EXAMPLE 1: Basic Melting Temperature Calculation")
    print("=" * 60)

    # Create adapter with default parameters
    adapter = Primer3Adapter()

    # Check if Primer3 is available
    if adapter.is_available():
        print("\n✓ Primer3 library is available (accurate calculations)")
    else:
        print("\n⚠ Primer3 not available (using fallback calculations)")

    # Test sequences with different GC content
    sequences = [
        ("AT-rich", "ATATATATATAT"),
        ("Balanced", "ATGCATGCATGC"),
        ("GC-rich", "GCGCGCGCGCGC"),
    ]

    print("\nMelting temperatures for different sequences:\n")
    print(f"{'Type':<12} {'Sequence':<20} {'Tm (°C)'}")
    print("-" * 50)

    for seq_type, sequence in sequences:
        tm = adapter.calculate_tm(sequence)
        print(f"{seq_type:<12} {sequence:<20} {tm:>6.1f}")


def example_custom_parameters():
    """Tm calculation with custom thermodynamic parameters."""
    print("\n" + "=" * 60)
    print("EXAMPLE 2: Custom Thermodynamic Parameters")
    print("=" * 60)

    sequence = "ATGCATGCATGCATGC"

    # Different salt concentrations
    conditions = [
        ("Low salt (10 mM)", ThermodynamicParams(mv_conc=10.0)),
        ("Standard (50 mM)", ThermodynamicParams(mv_conc=50.0)),
        ("High salt (200 mM)", ThermodynamicParams(mv_conc=200.0)),
    ]

    print(f"\nSequence: {sequence}")
    print("\nEffect of salt concentration on Tm:\n")
    print(f"{'Condition':<20} {'[Na+] (mM)':<15} {'Tm (°C)'}")
    print("-" * 50)

    for condition_name, params in conditions:
        adapter = Primer3Adapter(params=params)
        tm = adapter.calculate_tm(sequence)
        print(f"{condition_name:<20} {params.mv_conc:>10.1f}     {tm:>6.1f}")


def example_hairpin_detection():
    """Detect hairpin secondary structures."""
    print("\n" + "=" * 60)
    print("EXAMPLE 3: Hairpin Structure Detection")
    print("=" * 60)

    adapter = Primer3Adapter()

    # Test sequences - some with potential hairpins
    sequences = [
        ("Random", "ATGCGATCGTAGCTAGC", "No obvious hairpin"),
        ("Palindrome", "ATCGATCGATCGATCG", "Palindromic sequence"),
        ("Inverted repeat", "ATGCGCATNNNATGCGCAT", "Self-complementary ends"),
    ]

    print("\nHairpin analysis:\n")

    for name, sequence, description in sequences:
        hairpin_tm = adapter.calculate_hairpin_tm(sequence)

        print(f"{name}: {sequence}")
        print(f"  Description: {description}")
        print(f"  Hairpin Tm: {hairpin_tm:.1f}°C")

        if hairpin_tm > 40:
            print(f"  ⚠ WARNING: Strong hairpin structure detected!")
        elif hairpin_tm > 0:
            print(f"  ⚠ Potential weak hairpin structure")
        else:
            print(f"  ✓ No significant hairpin structure")
        print()


def example_homodimer_detection():
    """Detect homodimer formation."""
    print("=" * 60)
    print("EXAMPLE 4: Homodimer Detection")
    print("=" * 60)

    adapter = Primer3Adapter()

    # Test sequences
    sequences = [
        ("Short random", "ATGCGATC"),
        ("Self-complementary", "ATGCCGCAT"),
        ("Repeat region", "ATGATGATGATG"),
    ]

    print("\nHomodimer analysis:\n")

    for name, sequence in sequences:
        homodimer_tm = adapter.calculate_homodimer_tm(sequence)

        print(f"{name}: {sequence}")
        print(f"  Homodimer Tm: {homodimer_tm:.1f}°C")

        if homodimer_tm > 50:
            print(f"  ⚠ WARNING: Strong homodimer formation possible!")
        elif homodimer_tm > 30:
            print(f"  ⚠ Moderate homodimer risk")
        else:
            print(f"  ✓ Low homodimer risk")
        print()


def example_primer_design_check():
    """Complete primer quality check."""
    print("=" * 60)
    print("EXAMPLE 5: Comprehensive Primer Quality Check")
    print("=" * 60)

    adapter = Primer3Adapter()

    # Primer candidates to evaluate
    primers = {
        "Primer_A": "ATGCGATCGTAGCTAGC",
        "Primer_B": "GCGCGCGCGCGCGCGC",
        "Primer_C": "ATGCCGCATGCCGCAT",
    }

    print("\nEvaluating primer candidates:\n")

    for name, sequence in primers.items():
        print(f"{name}: {sequence}")

        # Calculate all parameters
        tm = adapter.calculate_tm(sequence)
        hairpin_tm = adapter.calculate_hairpin_tm(sequence)
        homodimer_tm = adapter.calculate_homodimer_tm(sequence)

        # Calculate GC content
        gc_content = (sequence.count('G') + sequence.count('C')) / len(sequence)

        print(f"  Length: {len(sequence)} bp")
        print(f"  GC Content: {gc_content:.1%}")
        print(f"  Melting Temperature: {tm:.1f}°C")
        print(f"  Hairpin Tm: {hairpin_tm:.1f}°C")
        print(f"  Homodimer Tm: {homodimer_tm:.1f}°C")

        # Quality assessment
        issues = []
        if not (55 <= tm <= 65):
            issues.append("Tm out of optimal range (55-65°C)")
        if hairpin_tm > 40:
            issues.append("Strong hairpin formation")
        if homodimer_tm > 50:
            issues.append("Strong homodimer formation")
        if not (0.4 <= gc_content <= 0.6):
            issues.append("GC content out of range (40-60%)")

        if issues:
            print(f"  ✗ Issues: {', '.join(issues)}")
        else:
            print(f"  ✓ Primer passes quality checks")
        print()


def main():
    """Run all examples."""
    print("\n")
    print("╔" + "═" * 58 + "╗")
    print("║" + " " * 6 + "DNA Commons - Thermodynamic Calculations" + " " * 10 + "║")
    print("╚" + "═" * 58 + "╝")
    print()

    example_basic_tm_calculation()
    example_custom_parameters()
    example_hairpin_detection()
    example_homodimer_detection()
    example_primer_design_check()

    print("=" * 60)
    print("Examples completed successfully!")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    main()
