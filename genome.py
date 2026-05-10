"""
genome.py — DNA Segment Representation & Reversal Operation

Instead of abstract signed integers, we represent a genome as an ordered list
of named DNA segments (gene blocks), each with an orientation (+/-).

A genome is: [(name, orientation), ...]
  e.g., [("COX1", +1), ("ND2", -1), ("CYTB", +1)]

A reversal of segment [i..j] reverses the sublist AND flips orientations.
"""

from typing import List, Tuple
import json

Gene = Tuple[str, int]   # (gene_name, orientation: +1 or -1)
Genome = List[Gene]


def make_genome(names: List[str], orientations: List[int] = None) -> Genome:
    """Create a genome from gene names and optional orientations."""
    if orientations is None:
        orientations = [1] * len(names)
    return list(zip(names, orientations))


def reverse_segment(genome: Genome, i: int, j: int) -> Genome:
    """
    Reverse the segment genome[i..j] (inclusive) and flip all orientations.
    Returns a new genome (does not mutate).
    """
    result = list(genome)
    segment = result[i:j+1]
    segment_reversed = [(name, -orient) for name, orient in reversed(segment)]
    result[i:j+1] = segment_reversed
    return result


def genome_to_str(genome: Genome) -> str:
    """Human-readable string: e.g. +COX1 -ND2 +CYTB"""
    parts = []
    for name, orient in genome:
        sign = "+" if orient == 1 else "-"
        parts.append(f"{sign}{name}")
    return "  ".join(parts)


def genome_to_signed_list(genome: Genome) -> List[int]:
    """
    Map gene names to integers by their index in the identity permutation.
    Used internally for breakpoint / HP computations.
    Returns a list of signed integers.
    """
    # Build name->index map (1-based)
    names = [g[0] for g in genome]
    name_to_idx = {n: i+1 for i, n in enumerate(sorted(set(names)))}
    return [orient * name_to_idx[name] for name, orient in genome]


def identity_genome(genome: Genome) -> Genome:
    """Return the identity (sorted) genome with all positive orientations."""
    names = sorted(set(g[0] for g in genome))
    return [(n, +1) for n in names]


def are_equal(g1: Genome, g2: Genome) -> bool:
    """Check if two genomes are identical."""
    return g1 == g2


def genome_to_dict(genome: Genome) -> List[dict]:
    """Serialize genome for JSON output to the UI."""
    return [{"name": name, "orientation": orient} for name, orient in genome]


# ── Demo ──────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    genes = ["COX1", "ND2", "CYTB", "ND4", "ND5"]
    g = make_genome(genes, [1, -1, 1, 1, -1])
    print("Original :", genome_to_str(g))
    g2 = reverse_segment(g, 1, 3)
    print("After reversal [1..3]:", genome_to_str(g2))
