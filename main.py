"""
main.py — Backend entry point.

Run this script to generate all JSON data consumed by the HTML/JS UI.
Usage:
    python main.py

Outputs:
    output/data.json  — all species data, pairwise distances, and sort steps
"""

import json
import os
import sys
from genome import genome_to_dict, genome_to_str, identity_genome
from data import SPECIES_DATA, get_species_genome, get_all_species
from algorithms import greedy_sort, hp_sort, reversal_distance, compute_hp_formula
from breakpoint import count_breakpoints, build_breakpoint_graph


def genome_steps_to_json(steps):
    """Convert algorithm steps to JSON-serialisable format."""
    result = []
    for s in steps:
        result.append({
            "step": s["step"],
            "reversal": list(s["reversal"]),
            "genome_before": genome_to_dict(s["genome_before"]),
            "genome_after": genome_to_dict(s["genome_after"]),
            "breakpoints_before": s["breakpoints_before"],
            "breakpoints_after": s["breakpoints_after"],
            "algorithm": s["algorithm"],
        })
    return result


def build_output():
    species_list = get_all_species()
    ref_species = "Human"
    ref_genome = get_species_genome(ref_species)

    # 1. Species summaries
    species_summaries = []
    for sp in species_list:
        g = get_species_genome(sp)
        bp = count_breakpoints(g)
        hp_info = compute_hp_formula(g)
        species_summaries.append({
            "name": sp,
            "description": SPECIES_DATA[sp]["description"],
            "genome": genome_to_dict(g),
            "genome_str": genome_to_str(g),
            "breakpoints": bp,
            "hp_formula": hp_info,
        })

    # 2. Pairwise distance matrix
    matrix = {}
    for sp1 in species_list:
        g1 = get_species_genome(sp1)
        matrix[sp1] = {}
        for sp2 in species_list:
            if sp1 == sp2:
                matrix[sp1][sp2] = 0
            else:
                g2 = get_species_genome(sp2)
                # Use HP steps as distance
                steps = hp_sort(g1, g2)
                matrix[sp1][sp2] = len(steps)

    # 3. Greedy steps for each species vs Human
    greedy_data = {}
    for sp in species_list:
        if sp == ref_species:
            greedy_data[sp] = []
            continue
        g = get_species_genome(sp)
        steps = greedy_sort(g, ref_genome)
        greedy_data[sp] = genome_steps_to_json(steps)

    # 4. HP steps for each species vs Human
    hp_data = {}
    for sp in species_list:
        if sp == ref_species:
            hp_data[sp] = []
            continue
        g = get_species_genome(sp)
        steps = hp_sort(g, ref_genome)
        hp_data[sp] = genome_steps_to_json(steps)

    return {
        "reference": ref_species,
        "gene_names": list(SPECIES_DATA[ref_species]["names"]),
        "species": species_summaries,
        "distance_matrix": matrix,
        "greedy_steps": greedy_data,
        "hp_steps": hp_data,
    }


def main():
    os.makedirs("output", exist_ok=True)
    print("Building genome data…")
    data = build_output()
    out_path = os.path.join("output", "data.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"✓ Written to {out_path}")
    print(f"  Species: {[s['name'] for s in data['species']]}")
    print(f"  Distance matrix:")
    species = [s['name'] for s in data['species']]
    header = f"{'':12s}" + "".join(f"{sp:10s}" for sp in species)
    print("  " + header)
    for sp1 in species:
        row = f"  {sp1:12s}" + "".join(f"{data['distance_matrix'][sp1][sp2]:<10d}" for sp2 in species)
        print(row)


if __name__ == "__main__":
    main()
