"""
algorithms.py — Greedy & Hannenhalli-Pevzner Algorithms

HP-inspired distance formula: d(π) = b(π) − c(π) + h(π) + f(π)
"""

from typing import List, Optional
from genome import Genome, reverse_segment, identity_genome, are_equal

Step = dict


# ─── Helpers ──────────────────────────────────────────────────────────────────

def _to_signed_perm(genome, ref_names):
    idx = {name: i+1 for i, name in enumerate(ref_names)}
    return [orient * idx[name] for name, orient in genome]


def _bp_vs_target(genome, target, ref_names):
    tgt_perm = _to_signed_perm(target, ref_names)
    tgt_pos = {v: i for i, v in enumerate(tgt_perm)}
    cur_perm = _to_signed_perm(genome, ref_names)
    mapped = [tgt_pos.get(v, -1) for v in cur_perm]
    n = len(mapped)
    ext = [-1] + mapped + [n]
    return sum(1 for i in range(len(ext)-1) if ext[i+1] - ext[i] != 1)


def _count_alternating_cycles(genome, target, ref_names):
    """
    Count alternating cycles in the breakpoint graph of (genome, target).
    Uses a successor-map walk alternating between genome-adjacency and
    target-adjacency edges. This is the core HP cycle metric.
    """
    cur_perm = _to_signed_perm(genome, ref_names)
    tgt_perm = _to_signed_perm(target, ref_names)
    n = len(cur_perm)
    cur_ext = [0] + cur_perm + [n + 1]
    tgt_ext = [0] + tgt_perm + [n + 1]

    cur_adj = {}
    for i in range(len(cur_ext) - 1):
        cur_adj[cur_ext[i]] = cur_ext[i+1]

    tgt_adj = {}
    for i in range(len(tgt_ext) - 1):
        tgt_adj[tgt_ext[i]] = tgt_ext[i+1]

    all_nodes = set(cur_ext) | set(tgt_ext)
    visited = set()
    cycles = 0

    for start in sorted(all_nodes):
        if start in visited:
            continue
        if start not in cur_adj:
            visited.add(start)
            continue
        node = start
        while node not in visited:
            visited.add(node)
            node = cur_adj.get(node, node)
            if node in visited:
                if node == start:
                    cycles += 1
                break
            visited.add(node)
            node = tgt_adj.get(node, node)
            if node in visited:
                if node == start:
                    cycles += 1
                break

    return cycles


# ─── Greedy Algorithm ─────────────────────────────────────────────────────────

def greedy_sort(genome: Genome, target: Optional[Genome] = None) -> List[Step]:
    """Greedy Breakpoint Reduction — 2-approximation."""
    if target is None:
        target = identity_genome(genome)

    ref_names = sorted(set(g[0] for g in genome) | set(g[0] for g in target))
    current = list(genome)
    steps = []

    while not are_equal(current, target) and len(steps) < 150:
        n = len(current)
        best_bp = _bp_vs_target(current, target, ref_names)
        best_reversal = best_genome = None

        for i in range(n):
            for j in range(i, n):
                candidate = reverse_segment(current, i, j)
                bp = _bp_vs_target(candidate, target, ref_names)
                if bp < best_bp:
                    best_bp = bp
                    best_reversal = (i, j)
                    best_genome = candidate

        if best_reversal is None:
            break

        bp_before  = _bp_vs_target(current, target, ref_names)
        cyc_before = _count_alternating_cycles(current, target, ref_names)
        cyc_after  = _count_alternating_cycles(best_genome, target, ref_names)

        steps.append({
            "step": len(steps) + 1,
            "reversal": best_reversal,
            "genome_before": list(current),
            "genome_after": best_genome,
            "breakpoints_before": bp_before,
            "breakpoints_after": best_bp,
            "cycles_before": cyc_before,
            "cycles_after": cyc_after,
            "cycle_delta": cyc_after - cyc_before,
            "algorithm": "Greedy",
        })
        current = best_genome

    return steps


# ─── HP-inspired Algorithm ────────────────────────────────────────────────────

def hp_sort(genome: Genome, target: Optional[Genome] = None) -> List[Step]:
    """
    HP-inspired Cycle-Aware Sorting.

    Primary: maximise alternating cycles (Δc = +1 preferred).
    Tiebreaker: minimise breakpoints.
    Fallback: greedy BP reduction.
    """
    if target is None:
        target = identity_genome(genome)

    ref_names = sorted(set(g[0] for g in genome) | set(g[0] for g in target))
    current = list(genome)
    steps = []

    while not are_equal(current, target) and len(steps) < 150:
        n = len(current)
        bp_before  = _bp_vs_target(current, target, ref_names)
        cyc_before = _count_alternating_cycles(current, target, ref_names)

        best_cyc = cyc_before
        best_bp  = bp_before
        best_reversal = best_genome = None

        for i in range(n):
            for j in range(i, n):
                candidate = reverse_segment(current, i, j)
                cyc = _count_alternating_cycles(candidate, target, ref_names)
                bp  = _bp_vs_target(candidate, target, ref_names)
                if (cyc > best_cyc) or (cyc == best_cyc and bp < best_bp):
                    best_cyc = cyc
                    best_bp  = bp
                    best_reversal = (i, j)
                    best_genome   = candidate

        if best_reversal is None:
            for i in range(n):
                for j in range(i, n):
                    candidate = reverse_segment(current, i, j)
                    bp = _bp_vs_target(candidate, target, ref_names)
                    if bp < best_bp:
                        best_bp = bp
                        best_reversal = (i, j)
                        best_genome   = candidate
            if best_reversal is None:
                break

        cyc_after = _count_alternating_cycles(best_genome, target, ref_names)
        bp_after  = _bp_vs_target(best_genome, target, ref_names)

        steps.append({
            "step": len(steps) + 1,
            "reversal": best_reversal,
            "genome_before": list(current),
            "genome_after": best_genome,
            "breakpoints_before": bp_before,
            "breakpoints_after": bp_after,
            "cycles_before": cyc_before,
            "cycles_after": cyc_after,
            "cycle_delta": cyc_after - cyc_before,
            "algorithm": "Hannenhalli-Pevzner",
        })
        current = best_genome

    return steps


def reversal_distance(genome: Genome, target: Optional[Genome] = None) -> int:
    return len(hp_sort(genome, target))


def compute_hp_formula(genome: Genome, target: Optional[Genome] = None) -> dict:
    """Return HP formula component breakdown: d = b − c + h + f."""
    from breakpoint import build_breakpoint_graph
    if target is None:
        target = identity_genome(genome)
    ref_names = sorted(set(g[0] for g in genome) | set(g[0] for g in target))
    b = _bp_vs_target(genome, target, ref_names)
    c = _count_alternating_cycles(genome, target, ref_names)
    graph = build_breakpoint_graph(genome)
    h = graph["hurdle_count"]
    f = 1 if graph["fortress_flag"] else 0
    return {
        "breakpoints": b,
        "cycles": c,
        "hurdles": h,
        "fortress": f,
        "distance_formula": max(0, b - c + h + f),
    }


def cycle_counts_over_steps(steps: List[Step]) -> List[int]:
    if not steps:
        return []
    counts = [steps[0]["cycles_before"]]
    for s in steps:
        counts.append(s["cycles_after"])
    return counts


def bp_counts_over_steps(steps: List[Step]) -> List[int]:
    if not steps:
        return []
    counts = [steps[0]["breakpoints_before"]]
    for s in steps:
        counts.append(s["breakpoints_after"])
    return counts


if __name__ == "__main__":
    from genome import make_genome
    genes = ["COX1", "ND2", "CYTB", "ND4", "ND5"]
    g = make_genome(genes, [1, -1, 1, 1, -1])
    steps_g = greedy_sort(g)
    steps_h = hp_sort(g)
    print(f"Greedy: {len(steps_g)} reversals")
    print(f"HP:     {len(steps_h)} reversals")
    for s in steps_h:
        print(f"  Step {s['step']}: Δc={s['cycle_delta']:+d}  BP {s['breakpoints_before']}→{s['breakpoints_after']}")
