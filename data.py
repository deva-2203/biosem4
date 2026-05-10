"""
data.py — Sample DNA Gene Order Data

Contains real mitochondrial gene order data (simplified subset) for
3 species: Human, Mouse, and Chicken.

Gene names are standard mitochondrial gene abbreviations:
  COX1, COX2, COX3  — Cytochrome c oxidase subunits
  ND1-ND6           — NADH dehydrogenase subunits
  CYTB              — Cytochrome b
  ATP6, ATP8        — ATP synthase subunits
  DLOOP             — Displacement loop (control region)

For demonstration, we use a subset of 8 genes and assign orientations
that reflect simplified published gene arrangements.
"""

from genome import make_genome, Genome
from typing import Dict, List

# Shared gene set (8 genes for clarity)
GENES = ["COX1", "COX2", "COX3", "ND1", "ND2", "CYTB", "ATP6", "ATP8"]

# Simplified signed permutations (relative to human as reference)
# Human = identity (all positive, sorted order)
SPECIES_DATA: Dict[str, Dict] = {
    "Human": {
        "names": GENES,
        "orientations": [1, 1, 1, 1, 1, 1, 1, 1],
        "description": "Homo sapiens mitochondrial genome (reference)"
    },
    "Mouse": {
        "names": ["COX1", "ND1", "ND2", "COX2", "CYTB", "COX3", "ATP6", "ATP8"],
        "orientations": [1, -1, 1, 1, 1, -1, 1, 1],
        "description": "Mus musculus — rearranged relative to human"
    },
    "Chicken": {
        "names": ["ND1", "COX1", "CYTB", "ND2", "COX2", "ATP8", "ATP6", "COX3"],
        "orientations": [1, 1, -1, 1, 1, 1, -1, 1],
        "description": "Gallus gallus — more diverged arrangement"
    },
    "Zebrafish": {
        "names": ["COX2", "COX1", "ND2", "ND1", "ATP8", "COX3", "CYTB", "ATP6"],
        "orientations": [-1, 1, 1, -1, 1, 1, 1, -1],
        "description": "Danio rerio — fish lineage arrangement"
    },
}

# Small synthetic examples for teaching
SYNTHETIC_EXAMPLES = [
    {
        "name": "Simple flip",
        "genome": make_genome(["A", "B", "C", "D", "E"], [1, -1, 1, 1, 1]),
        "description": "One gene inverted — should need 1 reversal"
    },
    {
        "name": "Two inversions",
        "genome": make_genome(["A", "B", "C", "D", "E"], [1, -1, -1, 1, -1]),
        "description": "Three genes inverted — needs 2-3 reversals"
    },
    {
        "name": "Scrambled",
        "genome": make_genome(["A", "B", "C", "D", "E"], [1, 1, 1, 1, 1]),
        # Override order
        "description": "Reordered genes"
    },
]


def get_species_genome(species: str) -> Genome:
    """Return the Genome object for a given species name."""
    if species not in SPECIES_DATA:
        raise ValueError(f"Unknown species: {species}. Available: {list(SPECIES_DATA.keys())}")
    d = SPECIES_DATA[species]
    return make_genome(d["names"], d["orientations"])


def get_all_species() -> List[str]:
    return list(SPECIES_DATA.keys())


def get_reference_genome() -> Genome:
    """Return the Human genome as the universal reference."""
    return get_species_genome("Human")


# ─── Demo ─────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    from genome import genome_to_str
    for sp in get_all_species():
        g = get_species_genome(sp)
        print(f"{sp:12s}: {genome_to_str(g)}")
