"""
Sequence Analysis Example

This example demonstrates how to use DNA Commons sequence analysis module
for statistical analysis and sequence manipulation.
"""

from dna_commons.sequence import SequenceAnalyzer
from dna_commons.sequence.utils import (
    reverse_complement,
    normalize_dna_sequence,
    split_sequence_into_codons,
    find_restriction_sites,
    calculate_molecular_weight
)


def example_basic_analysis():
    """Basic sequence analysis."""
    print("=" * 60)
    print("EXAMPLE 1: Basic Sequence Analysis")
    print("=" * 60)

    analyzer = SequenceAnalyzer()

    sequence = "ATGCGATCGTAGCTAGCGATCG"
    print(f"\nSequence: {sequence}")

    # Quick statistics
    stats = analyzer.quick_stats(sequence)

    print(f"\nBasic Statistics:")
    print(f"  Length: {stats['length']} bp")
    print(f"  GC Content: {stats['gc_content']:.2%}")
    print(f"  Nucleotide counts: {stats['nucleotide_counts']}")


def example_detailed_analysis():
    """Detailed sequence analysis with patterns."""
    print("\n" + "=" * 60)
    print("EXAMPLE 2: Detailed Sequence Analysis")
    print("=" * 60)

    analyzer = SequenceAnalyzer()

    sequence = "ATGCGATCGTAGCTAGCGATCGGCGCGCGCATGCATGC"
    print(f"\nSequence: {sequence}")
    print(f"Length: {len(sequence)} bp")

    # Detailed analysis
    analysis = analyzer.analyze_sequence(sequence, detailed=True)

    print(f"\nDetailed Analysis:")
    print(f"  GC Content: {analysis['gc_content']:.2%}")
    print(f"  Nucleotide Distribution: {analysis['nucleotide_distribution']}")

    if 'complexity_metrics' in analysis:
        print(f"  Complexity Metrics: {analysis['complexity_metrics']}")

    if 'patterns' in analysis:
        print(f"  Patterns Found: {analysis['patterns']}")


def example_sequence_comparison():
    """Compare two sequences."""
    print("\n" + "=" * 60)
    print("EXAMPLE 3: Sequence Comparison")
    print("=" * 60)

    analyzer = SequenceAnalyzer()

    # Original sequence and variants
    original = "ATGCGATCGTAGCTAGC"
    variant1 = "ATGCGATCGTAGCTAGC"  # Identical
    variant2 = "ATGCGATCGTAGCTAAC"  # 1 SNP
    variant3 = "ATGCGATC"            # Truncated

    sequences = [
        ("Identical", variant1),
        ("1 SNP", variant2),
        ("Truncated", variant3),
    ]

    print(f"\nOriginal: {original}\n")
    print("Comparisons:")

    for name, seq in sequences:
        comparison = analyzer.compare_sequences(original, seq)
        print(f"\n  {name}: {seq}")
        print(f"    Identity: {comparison['identity_percentage']:.1f}%")
        print(f"    Differences: {comparison.get('differences', 'N/A')}")


def example_reverse_complement():
    """Demonstrate reverse complement operation."""
    print("\n" + "=" * 60)
    print("EXAMPLE 4: Reverse Complement")
    print("=" * 60)

    sequences = [
        "ATGC",
        "GAATTC",  # EcoRI palindrome
        "ATGCGATCGTAGCTAGC",
    ]

    print("\nReverse complement transformations:\n")
    print(f"{'Original':<20} {'Reverse Complement':<20} {'Palindrome?'}")
    print("-" * 60)

    for seq in sequences:
        rev_comp = reverse_complement(seq)
        is_palindrome = seq == rev_comp
        palindrome_str = "Yes" if is_palindrome else "No"
        print(f"{seq:<20} {rev_comp:<20} {palindrome_str}")


def example_codon_analysis():
    """Analyze sequence in codons (triplets)."""
    print("\n" + "=" * 60)
    print("EXAMPLE 5: Codon Analysis")
    print("=" * 60)

    # Example coding sequence
    sequence = "ATGCGATCGTAGCTAGCGATCGTAG"

    print(f"\nSequence: {sequence}")
    print(f"Length: {len(sequence)} bp\n")

    # Analyze in all three reading frames
    for frame in [0, 1, 2]:
        codons = split_sequence_into_codons(sequence, frame=frame)
        print(f"Frame {frame}: {' '.join(codons)}")


def example_restriction_analysis():
    """Find restriction enzyme sites."""
    print("\n" + "=" * 60)
    print("EXAMPLE 6: Restriction Site Analysis")
    print("=" * 60)

    sequence = "ATGCGAATTCGATCGAATTCTAGCGATCG"

    # Common restriction enzymes
    enzymes = {
        "EcoRI": "GAATTC",
        "BamHI": "GGATCC",
        "PstI": "CTGCAG",
        "HindIII": "AAGCTT",
    }

    print(f"\nSequence: {sequence}")
    print(f"Length: {len(sequence)} bp\n")

    print("Restriction enzyme sites found:\n")

    for enzyme_name, recognition_site in enzymes.items():
        sites = find_restriction_sites(sequence, recognition_site)

        if sites:
            print(f"  {enzyme_name} ({recognition_site}): {len(sites)} site(s)")
            for pos in sites:
                context = sequence[max(0, pos-5):min(len(sequence), pos+len(recognition_site)+5)]
                print(f"    Position {pos}: ...{context}...")
        else:
            print(f"  {enzyme_name} ({recognition_site}): Not found")


def example_molecular_weight():
    """Calculate molecular weight of sequences."""
    print("\n" + "=" * 60)
    print("EXAMPLE 7: Molecular Weight Calculation")
    print("=" * 60)

    sequences = [
        ("Short primer", "ATGCGATCGT"),
        ("Medium fragment", "ATGC" * 25),
        ("Long fragment", "ATGC" * 100),
    ]

    print("\nMolecular weights:\n")
    print(f"{'Description':<20} {'Length (bp)':<12} {'MW (Da) ssDNA':<15} {'MW (Da) dsDNA'}")
    print("-" * 70)

    for desc, seq in sequences:
        length = len(seq)
        mw_single = calculate_molecular_weight(seq, single_strand=True)
        mw_double = calculate_molecular_weight(seq, single_strand=False)

        print(f"{desc:<20} {length:<12} {mw_single:>12.1f}   {mw_double:>12.1f}")


def example_sequence_normalization():
    """Demonstrate sequence normalization."""
    print("\n" + "=" * 60)
    print("EXAMPLE 8: Sequence Normalization")
    print("=" * 60)

    # Sequences with various formatting issues
    messy_sequences = [
        ("Lowercase", "atgcgatcg"),
        ("Mixed case", "AtGcGaTcG"),
        ("With spaces", "ATGC GATC GTAG"),
        ("With newlines", "ATGC\nGATC\nGTAG"),
    ]

    print("\nNormalizing sequences:\n")
    print(f"{'Type':<15} {'Input':<25} {'Normalized'}")
    print("-" * 60)

    for seq_type, messy_seq in messy_sequences:
        normalized = normalize_dna_sequence(messy_seq)
        # Show spaces/newlines as visible characters
        display_input = messy_seq.replace(' ', '␣').replace('\n', '↵')
        print(f"{seq_type:<15} {display_input:<25} {normalized}")


def main():
    """Run all examples."""
    print("\n")
    print("╔" + "═" * 58 + "╗")
    print("║" + " " * 10 + "DNA Commons - Sequence Analysis" + " " * 16 + "║")
    print("╚" + "═" * 58 + "╝")
    print()

    example_basic_analysis()
    example_detailed_analysis()
    example_sequence_comparison()
    example_reverse_complement()
    example_codon_analysis()
    example_restriction_analysis()
    example_molecular_weight()
    example_sequence_normalization()

    print("\n" + "=" * 60)
    print("Examples completed successfully!")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    main()
