"""
data.py — Sample DNA Gene Order Data

Contains real mitochondrial gene order data (simplified subset) for
6 species: Human, Mouse, Chicken, Zebrafish, Fruit Fly, Frog.
"""

from genome import make_genome, Genome
from typing import Dict, List

GENES = ["COX1", "COX2", "COX3", "ND1", "ND2", "CYTB", "ATP6", "ATP8"]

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
        "description": "Gallus gallus — bird lineage arrangement"
    },
    "Zebrafish": {
        "names": ["COX2", "COX1", "ND2", "ND1", "ATP8", "COX3", "CYTB", "ATP6"],
        "orientations": [-1, 1, 1, -1, 1, 1, 1, -1],
        "description": "Danio rerio — fish lineage arrangement"
    },
    "FruitFly": {
        "names": ["ND2", "COX1", "ATP8", "ATP6", "COX2", "ND1", "COX3", "CYTB"],
        "orientations": [1, 1, -1, 1, 1, -1, 1, -1],
        "description": "Drosophila melanogaster — insect lineage"
    },
    "Frog": {
        "names": ["COX3", "ATP6", "COX2", "ND2", "CYTB", "COX1", "ATP8", "ND1"],
        "orientations": [-1, 1, 1, 1, -1, 1, 1, -1],
        "description": "Xenopus laevis — amphibian lineage"
    },
}


def get_species_genome(species: str) -> Genome:
    if species not in SPECIES_DATA:
        raise ValueError(f"Unknown species: {species}. Available: {list(SPECIES_DATA.keys())}")
    d = SPECIES_DATA[species]
    return make_genome(d["names"], d["orientations"])


def get_all_species() -> List[str]:
    return list(SPECIES_DATA.keys())


def get_reference_genome() -> Genome:
    return get_species_genome("Human")


if __name__ == "__main__":
    from genome import genome_to_str
    for sp in get_all_species():
        g = get_species_genome(sp)
        print(f"{sp:12s}: {genome_to_str(g)}")
