"""
algorithms.py — Greedy & Hannenhalli-Pevzner Algorithms

Works on genomes represented as lists of (name, orientation) tuples.
Both algorithms transform source → target genome using reversal steps.
"""

from typing import List, Tuple, Optional
from genome import Genome, reverse_segment, genome_to_str, identity_genome, are_equal


Step = dict


# ─── Internal helpers ─────────────────────────────────────────────────────────

def _make_canonical_ref(genome: Genome) -> List[str]:
    """Sorted gene names to use as a stable reference index."""
    return sorted(set(g[0] for g in genome))


def _to_signed_perm(genome: Genome, ref_names: List[str]) -> List[int]:
    """Map genome → signed integer list using ref_names as 1-based index."""
    idx = {name: i+1 for i, name in enumerate(ref_names)}
    return [orient * idx[name] for name, orient in genome]


def _count_bp_perm(perm: List[int], n: int) -> int:
    """Count breakpoints in a signed perm of length n (relative to identity)."""
    ext = [0] + list(perm) + [n + 1]
    return sum(1 for i in range(len(ext)-1) if ext[i+1] - ext[i] != 1)


def _count_bp(genome: Genome, ref_names: List[str]) -> int:
    perm = _to_signed_perm(genome, ref_names)
    return _count_bp_perm(perm, len(perm))


def _ordered_pairs(genome: Genome, ref_names: List[str]) -> int:
    """Count adjacent pairs already correct (proxy for cycle count)."""
    perm = _to_signed_perm(genome, ref_names)
    n = len(perm)
    ext = [0] + perm + [n + 1]
    return sum(1 for i in range(len(ext)-1) if ext[i+1] - ext[i] == 1)


def _remap_target(source: Genome, target: Genome) -> Genome:
    """
    Re-express target genome in source's gene name space so that
    the 'identity' for comparison is the target ordering.
    We concatenate source+target to get a unified reference.
    """
    return target  # used directly with shared ref_names


# ─── Greedy Algorithm ─────────────────────────────────────────────────────────

def greedy_sort(genome: Genome, target: Optional[Genome] = None) -> List[Step]:
    """
    Greedy Breakpoint Reduction — at each step picks the reversal that
    most reduces breakpoints toward the target. 2-approximation.
    """
    if target is None:
        target = identity_genome(genome)

    ref_names = sorted(set(g[0] for g in genome) | set(g[0] for g in target))
    current = list(genome)
    steps = []
    max_iters = 100

    while not are_equal(current, target) and len(steps) < max_iters:
        n = len(current)

        # Express target as signed perm in our reference
        tgt_perm = _to_signed_perm(target, ref_names)
        # Express current
        cur_perm = _to_signed_perm(current, ref_names)

        # Count breakpoints of current vs target using target as the "identity"
        def bp_vs_target(g):
            p = _to_signed_perm(g, ref_names)
            # Build a remapping so target looks like identity
            tgt_pos = {v: i for i, v in enumerate(tgt_perm)}
            mapped = [tgt_pos.get(v, 0) for v in p]
            n2 = len(mapped)
            ext = [-1] + mapped + [n2]
            return sum(1 for i in range(len(ext)-1) if ext[i+1] - ext[i] != 1)

        best_bp = bp_vs_target(current)
        best_reversal = None
        best_genome = None

        for i in range(n):
            for j in range(i, n):
                candidate = reverse_segment(current, i, j)
                bp = bp_vs_target(candidate)
                if bp < best_bp:
                    best_bp = bp
                    best_reversal = (i, j)
                    best_genome = candidate

        if best_reversal is None:
            break

        steps.append({
            "step": len(steps) + 1,
            "reversal": best_reversal,
            "genome_before": list(current),
            "genome_after": best_genome,
            "breakpoints_before": bp_vs_target(current),
            "breakpoints_after": best_bp,
            "algorithm": "Greedy",
        })
        current = best_genome

    return steps


# ─── HP-inspired Algorithm ────────────────────────────────────────────────────

def hp_sort(genome: Genome, target: Optional[Genome] = None) -> List[Step]:
    """
    HP-inspired algorithm: at each step chooses the reversal that maximises
    correctly-ordered adjacent pairs toward the target (proxy for cycle gain).
    Falls back to greedy if no improvement found.
    """
    if target is None:
        target = identity_genome(genome)

    ref_names = sorted(set(g[0] for g in genome) | set(g[0] for g in target))
    tgt_perm = _to_signed_perm(target, ref_names)
    tgt_pos = {v: i for i, v in enumerate(tgt_perm)}

    def score(g):
        """Count adjacent pairs already in target order (higher = better)."""
        p = _to_signed_perm(g, ref_names)
        mapped = [tgt_pos.get(v, -99) for v in p]
        n2 = len(mapped)
        ext = [-1] + mapped + [n2]
        return sum(1 for i in range(len(ext)-1) if ext[i+1] - ext[i] == 1)

    def bp_vs_target(g):
        p = _to_signed_perm(g, ref_names)
        mapped = [tgt_pos.get(v, -99) for v in p]
        n2 = len(mapped)
        ext = [-1] + mapped + [n2]
        return sum(1 for i in range(len(ext)-1) if ext[i+1] - ext[i] != 1)

    current = list(genome)
    steps = []
    max_iters = 100

    while not are_equal(current, target) and len(steps) < max_iters:
        n = len(current)
        best_score = score(current)
        best_reversal = None
        best_genome = None

        for i in range(n):
            for j in range(i, n):
                candidate = reverse_segment(current, i, j)
                s = score(candidate)
                if s > best_score:
                    best_score = s
                    best_reversal = (i, j)
                    best_genome = candidate

        # Fallback to greedy if no improvement in ordered pairs
        if best_reversal is None:
            best_bp = bp_vs_target(current)
            for i in range(n):
                for j in range(i, n):
                    candidate = reverse_segment(current, i, j)
                    bp = bp_vs_target(candidate)
                    if bp < best_bp:
                        best_bp = bp
                        best_reversal = (i, j)
                        best_genome = candidate
            if best_reversal is None:
                break

        bp_before = bp_vs_target(current)
        bp_after  = bp_vs_target(best_genome)
        steps.append({
            "step": len(steps) + 1,
            "reversal": best_reversal,
            "genome_before": list(current),
            "genome_after": best_genome,
            "breakpoints_before": bp_before,
            "breakpoints_after": bp_after,
            "algorithm": "Hannenhalli-Pevzner",
        })
        current = best_genome

    return steps


def reversal_distance(genome: Genome, target: Optional[Genome] = None) -> int:
    """Return reversal distance (step count from hp_sort)."""
    return len(hp_sort(genome, target))


def compute_hp_formula(genome: Genome) -> dict:
    """Return HP formula component breakdown for display."""
    from breakpoint import count_breakpoints, build_breakpoint_graph
    b = count_breakpoints(genome)
    graph = build_breakpoint_graph(genome)
    c = graph["num_cycles"]
    odd_cycles = sum(1 for cyc in graph["cycles"] if len(cyc) % 2 == 1)
    return {
        "breakpoints": b,
        "cycles": c,
        "odd_cycles": odd_cycles,
        "distance_formula": max(0, b - c + odd_cycles),
    }


# ─── Demo ─────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    from genome import make_genome
    genes = ["COX1", "ND2", "CYTB", "ND4", "ND5"]
    g = make_genome(genes, [1, -1, 1, 1, -1])

    print("=== Greedy Sort ===")
    steps = greedy_sort(g)
    for s in steps:
        print(f"  Step {s['step']}: Reverse [{s['reversal'][0]},{s['reversal'][1]}]"
              f"  BP: {s['breakpoints_before']} -> {s['breakpoints_after']}")
    print(f"Total reversals: {len(steps)}\n")

    print("=== HP Sort ===")
    steps2 = hp_sort(g)
    for s in steps2:
        print(f"  Step {s['step']}: Reverse [{s['reversal'][0]},{s['reversal'][1]}]"
              f"  BP: {s['breakpoints_before']} -> {s['breakpoints_after']}")
    print(f"Total reversals: {len(steps2)}")
