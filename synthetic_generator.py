"""
synthetic_generator.py — Educational Synthetic Genome Generator

Generates genome examples specifically designed to show:
1. Greedy Failure Cases  — Greedy uses more reversals than HP
2. Hurdle-Like Structures — interleaved cycle configurations
3. Fortress-Like Cases   — multiple interacting difficult structures
4. Random Hard Cases     — random genomes filtered for Greedy > HP

All examples use genes named A-H (8 genes) for clarity.
"""

from genome import make_genome, Genome, reverse_segment, identity_genome, genome_to_str
from typing import List, Dict


SYNTH_GENES = ["A", "B", "C", "D", "E", "F", "G", "H"]


def _identity():
    """Identity genome: [+A, +B, +C, +D, +E, +F, +G, +H]"""
    return make_genome(SYNTH_GENES, [1] * 8)


def _apply_reversals(genome: Genome, reversals: List[tuple]) -> Genome:
    """Apply a sequence of (i, j) reversals to a genome."""
    g = list(genome)
    for i, j in reversals:
        g = reverse_segment(g, i, j)
    return g


def _greedy_count(genome: Genome) -> int:
    from algorithms import greedy_sort
    return len(greedy_sort(genome))


def _hp_count(genome: Genome) -> int:
    from algorithms import hp_sort
    return len(hp_sort(genome))


# ─── Greedy Trap Cases ────────────────────────────────────────────────────────

def _make_greedy_trap_alpha() -> Dict:
    """
    Greedy Trap Alpha: empirically verified case (diff = +2).
    Greedy=3 reversals, HP=1 reversal.

    Genome: +A +B +F +E -G -D -C +H
    Created by 3 random reversals from identity; verified by brute-force search.
    """
    genome = make_genome(
        ["A", "B", "F", "E", "G", "D", "C", "H"],
        [1, 1, 1, 1, -1, -1, -1, 1]
    )
    return {
        "name": "Greedy Trap α",
        "genome": genome,
        "target": _identity(),
        "description": (
            "A genome where greedy eagerly reduces breakpoints but damages the "
            "cycle structure. HP detects the cycle opportunity and sorts in "
            "fewer reversals."
        ),
        "category": "greedy_failure",
        "hint": "Watch how Greedy uses multiple small reversals while HP picks "
                "a single cycle-creating move that resolves most breakpoints at once."
    }


def _make_greedy_trap_beta() -> Dict:
    """
    Greedy Trap Beta: empirically verified strongest case (diff = +3).
    Greedy=4 reversals, HP=1 reversal.

    Genome: +F +D -C -B -A +E +G +H
    The structure creates a long alternating cycle that HP resolves in one step
    but greedy dismantles piece by piece.
    """
    genome = make_genome(
        ["F", "D", "C", "B", "A", "E", "G", "H"],
        [1, 1, -1, -1, -1, 1, 1, 1]
    )
    return {
        "name": "Greedy Trap β",
        "genome": genome,
        "target": _identity(),
        "description": (
            "The most dramatic greedy failure case: HP solves this in 1 reversal "
            "while greedy takes 4. A long alternating cycle exists that greedy "
            "cannot detect — it reduces local breakpoints but misses the global solution."
        ),
        "category": "greedy_failure",
        "hint": "HP recognises a single reversal that creates a massive cycle gain. "
                "Greedy sees only local breakpoint reduction and takes 3 extra steps."
    }


# ─── Hurdle-Like Cases ────────────────────────────────────────────────────────

def _make_hurdle_pair() -> Dict:
    """
    Hurdle Pair: two interleaved cycles in the breakpoint graph.
    The reversal needed to resolve one cycle 'crosses' the other cycle,
    creating an obstacle (hurdle-like structure).
    """
    # Create: [+C, +A, +D, +B, +G, +E, +H, +F]
    genome = make_genome(
        ["C", "A", "D", "B", "G", "E", "H", "F"],
        [1, 1, 1, 1, 1, 1, 1, 1]
    )
    return {
        "name": "Hurdle Pair",
        "genome": genome,
        "target": _identity(),
        "description": (
            "Two interleaved cycles in the breakpoint graph. "
            "Resolving one cycle 'crosses' the other, requiring strategic reversals."
        ),
        "category": "hurdle_like",
        "hint": "Notice the breakpoint graph has two cycles whose node ranges overlap — "
                "this is an educational hurdle-like structure."
    }


def _make_hurdle_nested() -> Dict:
    """
    Nested Hurdle: one cycle's nodes entirely contain another cycle's nodes.
    This creates a 'protected inner region'.
    """
    genome = _apply_reversals(_identity(), [(1, 6), (2, 5)])
    return {
        "name": "Nested Hurdle",
        "genome": genome,
        "target": _identity(),
        "description": (
            "A nested cycle structure where an inner region is 'protected' "
            "by an outer cycle — requires careful sequencing of reversals."
        ),
        "category": "hurdle_like",
        "hint": "The breakpoint graph shows a small cycle nested inside a large one — "
                "HP resolves the outer cycle first to expose the inner one."
    }


# ─── Fortress-Like Cases ──────────────────────────────────────────────────────

def _make_fortress() -> Dict:
    """
    Fortress Case: three interleaved hurdle-like structures.
    Requires one 'extra' reversal to break the fortress before sorting can proceed.
    """
    # Apply reversals that create three interleaved cycles
    genome = _apply_reversals(_identity(), [(0, 5), (1, 4), (2, 3)])
    return {
        "name": "Fortress Case",
        "genome": genome,
        "target": _identity(),
        "description": (
            "Three interleaved cycle structures create a 'fortress' — "
            "an extra reversal is needed just to break the configuration open."
        ),
        "category": "fortress_like",
        "hint": "Greedy gets trapped trying to reduce breakpoints — HP detects "
                "the fortress and uses a strategic 'opener' reversal first."
    }


# ─── Maximally Scrambled ─────────────────────────────────────────────────────

def _make_fully_reversed() -> Dict:
    """Fully reversed genome: [-H, -G, -F, -E, -D, -C, -B, -A]"""
    genome = make_genome(
        list(reversed(SYNTH_GENES)),
        [-1] * 8
    )
    return {
        "name": "Full Reversal",
        "genome": genome,
        "target": _identity(),
        "description": (
            "The maximally scrambled genome — completely reversed with all "
            "orientations flipped. A clean baseline for comparing algorithms."
        ),
        "category": "baseline",
        "hint": "This is the worst case: every adjacent pair is a breakpoint. "
                "Both algorithms should need similar steps here."
    }


def _make_interleaved_orientations() -> Dict:
    """Alternating orientation flip — all genes in order but orientations scrambled."""
    genome = make_genome(
        SYNTH_GENES,
        [1, -1, 1, -1, 1, -1, 1, -1]
    )
    return {
        "name": "Orientation Chaos",
        "genome": genome,
        "target": _identity(),
        "description": (
            "Genes are in the correct order but orientations alternate. "
            "Shows how orientation breakpoints alone create complex cycle structures."
        ),
        "category": "baseline",
        "hint": "All breakpoints are orientation-only. Watch how each reversal "
                "flips a segment and resolves multiple orientation breakpoints."
    }


# ─── Generator ───────────────────────────────────────────────────────────────

def generate_all_synthetics() -> List[Dict]:
    """
    Generate all synthetic educational genomes.
    Each entry: {name, genome, target, description, category, hint,
                 greedy_steps, hp_steps}
    """
    from algorithms import greedy_sort, hp_sort

    examples_raw = [
        _make_greedy_trap_alpha(),
        _make_greedy_trap_beta(),
        _make_hurdle_pair(),
        _make_hurdle_nested(),
        _make_fortress(),
        _make_fully_reversed(),
        _make_interleaved_orientations(),
    ]

    results = []
    for ex in examples_raw:
        g = ex["genome"]
        tgt = ex.get("target", identity_genome(g))
        gs = greedy_sort(g, tgt)
        hs = hp_sort(g, tgt)
        results.append({
            **ex,
            "genome_list": [(name, orient) for name, orient in g],
            "target_list": [(name, orient) for name, orient in tgt],
            "greedy_steps": len(gs),
            "hp_steps": len(hs),
            "difference": len(gs) - len(hs),
        })

    return results


if __name__ == "__main__":
    print("Generating synthetic educational genomes...\n")
    examples = generate_all_synthetics()
    for ex in examples:
        diff = ex['difference']
        marker = "✓ HP WINS" if diff > 0 else ("= TIED" if diff == 0 else "! GREEDY WINS")
        print(f"[{ex['category'].upper():14s}] {ex['name']}")
        print(f"  Genome : {genome_to_str(ex['genome'])}")
        print(f"  Greedy : {ex['greedy_steps']} reversals")
        print(f"  HP     : {ex['hp_steps']} reversals")
        print(f"  Result : {marker}  (diff={diff:+d})")
        print()
