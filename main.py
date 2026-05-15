"""
main.py — Backend entry point.

Run this script to generate all JSON data consumed by the HTML/JS UI.
Usage:
    python main.py

Outputs:
    output/data.json  — all species data, pairwise distances, sort steps,
                        cycle evolution, and synthetic examples
"""

import json
import os
from genome import genome_to_dict, genome_to_str, identity_genome
from data import SPECIES_DATA, get_species_genome, get_all_species
from algorithms import (
    greedy_sort, hp_sort, reversal_distance, compute_hp_formula,
    cycle_counts_over_steps, bp_counts_over_steps
)
from breakpoint import count_breakpoints, build_breakpoint_graph
from synthetic_generator import generate_all_synthetics


def steps_to_json(steps):
    result = []
    for s in steps:
        result.append({
            "step": s["step"],
            "reversal": list(s["reversal"]),
            "genome_before": genome_to_dict(s["genome_before"]),
            "genome_after": genome_to_dict(s["genome_after"]),
            "breakpoints_before": s["breakpoints_before"],
            "breakpoints_after": s["breakpoints_after"],
            "cycles_before": s.get("cycles_before", 0),
            "cycles_after": s.get("cycles_after", 0),
            "cycle_delta": s.get("cycle_delta", 0),
            "algorithm": s["algorithm"],
        })
    return result


def graph_to_json(graph):
    return {
        "nodes": graph["nodes"],
        "black_edges": [list(e) for e in graph["black_edges"]],
        "gray_edges": [list(e) for e in graph["gray_edges"]],
        "cycles": [list(c) for c in graph["cycles"]],
        "num_cycles": graph["num_cycles"],
        "cycle_classes": graph["cycle_classes"],
        "hurdle_count": graph["hurdle_count"],
        "fortress_flag": graph["fortress_flag"],
    }


def build_output():
    species_list = get_all_species()
    ref_species = "Human"
    ref_genome = get_species_genome(ref_species)

    print("  Building species summaries...")
    species_summaries = []
    for sp in species_list:
        g = get_species_genome(sp)
        hp_info = compute_hp_formula(g, ref_genome)
        graph = build_breakpoint_graph(g)
        species_summaries.append({
            "name": sp,
            "description": SPECIES_DATA[sp]["description"],
            "genome": genome_to_dict(g),
            "genome_str": genome_to_str(g),
            "breakpoints": hp_info["breakpoints"],
            "hp_formula": hp_info,
            "initial_graph": graph_to_json(graph),
        })

    print("  Building pairwise distance matrix...")
    matrix = {}
    for sp1 in species_list:
        g1 = get_species_genome(sp1)
        matrix[sp1] = {}
        for sp2 in species_list:
            if sp1 == sp2:
                matrix[sp1][sp2] = 0
            else:
                g2 = get_species_genome(sp2)
                matrix[sp1][sp2] = len(hp_sort(g1, g2))

    print("  Computing greedy + HP steps with cycle evolution...")
    greedy_data = {}
    hp_data = {}
    cycle_evolution = {}

    for sp in species_list:
        if sp == ref_species:
            greedy_data[sp] = []
            hp_data[sp] = []
            cycle_evolution[sp] = {"greedy_cycles": [], "hp_cycles": [],
                                   "greedy_bp": [], "hp_bp": []}
            continue
        g = get_species_genome(sp)
        gs = greedy_sort(g, ref_genome)
        hs = hp_sort(g, ref_genome)
        greedy_data[sp] = steps_to_json(gs)
        hp_data[sp] = steps_to_json(hs)
        cycle_evolution[sp] = {
            "greedy_cycles": cycle_counts_over_steps(gs),
            "hp_cycles": cycle_counts_over_steps(hs),
            "greedy_bp": bp_counts_over_steps(gs),
            "hp_bp": bp_counts_over_steps(hs),
        }

    print("  Generating synthetic examples...")
    synthetics_raw = generate_all_synthetics()
    synthetics_json = []
    for ex in synthetics_raw:
        g = ex["genome"]
        tgt = ex.get("target", identity_genome(g))
        gs = greedy_sort(g, tgt)
        hs = hp_sort(g, tgt)
        graph = build_breakpoint_graph(g)
        synthetics_json.append({
            "name": ex["name"],
            "description": ex["description"],
            "category": ex["category"],
            "hint": ex["hint"],
            "genome": genome_to_dict(g),
            "target": genome_to_dict(tgt),
            "greedy_steps": steps_to_json(gs),
            "hp_steps": steps_to_json(hs),
            "greedy_count": len(gs),
            "hp_count": len(hs),
            "difference": len(gs) - len(hs),
            "initial_graph": graph_to_json(graph),
            "cycle_evolution": {
                "greedy_cycles": cycle_counts_over_steps(gs),
                "hp_cycles": cycle_counts_over_steps(hs),
                "greedy_bp": bp_counts_over_steps(gs),
                "hp_bp": bp_counts_over_steps(hs),
            },
        })

    return {
        "reference": ref_species,
        "gene_names": list(SPECIES_DATA[ref_species]["names"]),
        "species": species_summaries,
        "distance_matrix": matrix,
        "greedy_steps": greedy_data,
        "hp_steps": hp_data,
        "cycle_evolution": cycle_evolution,
        "synthetic_examples": synthetics_json,
    }


def main():
    os.makedirs("output", exist_ok=True)
    print("Building genome data…")
    data = build_output()
    out_path = os.path.join("output", "data.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\n✓ Written to {out_path}")
    print(f"  Species: {[s['name'] for s in data['species']]}")
    print(f"  Synthetic examples: {len(data['synthetic_examples'])}")

    print(f"\n  Synthetic comparison:")
    for ex in data['synthetic_examples']:
        diff = ex['difference']
        marker = "HP WINS ✓" if diff > 0 else ("TIED =" if diff == 0 else "GREEDY WINS !")
        print(f"    {ex['name']:22s}  Greedy={ex['greedy_count']}  HP={ex['hp_count']}  [{marker}]")

    print(f"\n  Distance matrix:")
    species = [s['name'] for s in data['species']]
    header = f"{'':14s}" + "".join(f"{sp:12s}" for sp in species)
    print("  " + header)
    for sp1 in species:
        row = f"  {sp1:14s}" + "".join(f"{data['distance_matrix'][sp1][sp2]:<12d}" for sp2 in species)
        print(row)


if __name__ == "__main__":
    main()
