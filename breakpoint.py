"""
breakpoint.py — Breakpoint Counting & Breakpoint Graph

A breakpoint is a position in the permutation where consecutive elements
are NOT consecutive in the identity permutation.

The breakpoint graph (Hannenhalli-Pevzner model) is constructed by:
  1. Converting each signed gene g into two nodes: g_tail and g_head.
  2. Black edges — connect consecutive gene endpoints in the source genome.
  3. Gray edges  — connect the same endpoints as they appear in the identity genome.

Cycle count in the graph determines the reversal distance.
"""

from typing import List, Dict, Set, Tuple
from genome import Genome, genome_to_signed_list


# ─── Breakpoint counting ──────────────────────────────────────────────────────

def count_breakpoints(genome: Genome) -> int:
    """
    Count breakpoints in the genome relative to the identity permutation.
    A breakpoint exists between pos i and i+1 if the signed values are not
    adjacent in the identity (i.e. perm[i+1] != perm[i] + 1).
    Also considers the sentinel 0 at the start and n+1 at the end.
    """
    perm = genome_to_signed_list(genome)
    n = len(perm)
    ext = [0] + perm + [n + 1]
    bp = 0
    for i in range(len(ext) - 1):
        if ext[i+1] - ext[i] != 1:
            bp += 1
    return bp


def get_breakpoint_positions(genome: Genome) -> List[int]:
    """Return the indices (in the extended permutation) that are breakpoints."""
    perm = genome_to_signed_list(genome)
    n = len(perm)
    ext = [0] + perm + [n + 1]
    positions = []
    for i in range(len(ext) - 1):
        if ext[i+1] - ext[i] != 1:
            positions.append(i)
    return positions


# ─── Breakpoint Graph ─────────────────────────────────────────────────────────

def _gene_nodes(signed_val: int) -> Tuple[int, int]:
    """
    For a signed integer g:
      positive g  -> (tail = 2k-1, head = 2k)  left=tail, right=head
      negative g  -> (head = 2k,   tail = 2k-1) left=head, right=tail
    Returns (left_node, right_node) as seen reading left to right.
    """
    k = abs(signed_val)
    tail, head = 2*k - 1, 2*k
    if signed_val > 0:
        return (tail, head)
    else:
        return (head, tail)


def build_breakpoint_graph(genome: Genome) -> Dict:
    """
    Build the breakpoint graph for the given genome relative to identity.

    Returns a dict with:
      - 'nodes'         : list of node ids
      - 'black_edges'   : list of (u, v) — source genome adjacencies
      - 'gray_edges'    : list of (u, v) — identity genome adjacencies
      - 'cycles'        : list of cycles (each a list of node ids)
      - 'num_cycles'    : int
      - 'cycle_lengths' : list of ints — length of each cycle
      - 'cycle_classes' : list of str  — 'short'/'medium'/'long' per cycle
      - 'hurdle_count'  : int — number of hurdle-like structures (educational heuristic)
      - 'fortress_flag' : bool — True if ≥3 hurdle-like structures exist
    """
    perm = genome_to_signed_list(genome)
    n = len(perm)

    # Build node sequence from source genome (with sentinels)
    source_nodes = [0]  # sentinel left
    for g in perm:
        left, right = _gene_nodes(g)
        source_nodes.append(left)
        source_nodes.append(right)
    source_nodes.append(2*n + 1)  # sentinel right

    # Black edges: connect right-node of gene i with left-node of gene i+1
    # In source_nodes: pairs at positions (1,2), (3,4)... are gene endpoints;
    # adjacencies are at positions (2,3), (4,5)... i.e. odd->even->odd...
    # We want edges between consecutive genes: source_nodes[2k] -- source_nodes[2k+1]
    black_edges = []
    for i in range(0, len(source_nodes) - 1, 2):
        # i is a right-node, i+1 is the next left-node
        black_edges.append((source_nodes[i], source_nodes[i+1]))

    # Identity genome: all genes positive in sorted order 1..n
    identity_nodes = [0]
    for g in range(1, n+1):
        left, right = _gene_nodes(g)
        identity_nodes.append(left)
        identity_nodes.append(right)
    identity_nodes.append(2*n + 1)

    # Gray edges: identity adjacencies
    gray_edges = []
    for i in range(0, len(identity_nodes) - 1, 2):
        gray_edges.append((identity_nodes[i], identity_nodes[i+1]))

    # Build adjacency for cycle detection
    all_nodes = set(source_nodes) | set(identity_nodes)
    adj: Dict[int, List] = {v: [] for v in all_nodes}
    for u, v in black_edges:
        adj[u].append(('black', v))
        adj[v].append(('black', u))
    for u, v in gray_edges:
        adj[u].append(('gray', v))
        adj[v].append(('gray', u))

    # Find alternating cycles
    cycles = _find_alternating_cycles(adj, all_nodes, black_edges, gray_edges)

    # Classify cycles
    cycle_lengths = [len(c) for c in cycles]
    cycle_classes = _classify_cycles(cycle_lengths)

    # Hurdle-like detection (educational heuristic)
    hurdle_count = _detect_hurdle_like(cycles)
    fortress_flag = hurdle_count >= 3

    return {
        "nodes": sorted(all_nodes),
        "black_edges": black_edges,
        "gray_edges": gray_edges,
        "cycles": cycles,
        "num_cycles": len(cycles),
        "cycle_lengths": cycle_lengths,
        "cycle_classes": cycle_classes,
        "hurdle_count": hurdle_count,
        "fortress_flag": fortress_flag,
    }


def _find_alternating_cycles(adj, all_nodes, black_edges, gray_edges):
    """Find all alternating (black-gray) cycles in the breakpoint graph."""
    edge_color = {}
    for u, v in black_edges:
        edge_color[(u, v)] = 'black'
        edge_color[(v, u)] = 'black'
    for u, v in gray_edges:
        edge_color[(u, v)] = 'gray'
        edge_color[(v, u)] = 'gray'

    visited_edges = set()
    cycles = []

    for start in sorted(all_nodes):
        for color, neighbor in adj[start]:
            if color != 'black':
                continue
            edge_key = (min(start, neighbor), max(start, neighbor), 'black')
            if edge_key in visited_edges:
                continue
            # Trace the alternating cycle
            cycle = [start]
            visited_edges.add(edge_key)
            current = neighbor
            last_color = 'black'
            while current != start:
                cycle.append(current)
                next_color = 'gray' if last_color == 'black' else 'black'
                moved = False
                for c, nb in adj[current]:
                    if c != next_color:
                        continue
                    ek = (min(current, nb), max(current, nb), c)
                    if ek in visited_edges:
                        continue
                    visited_edges.add(ek)
                    current = nb
                    last_color = c
                    moved = True
                    break
                if not moved:
                    break
            if current == start and len(cycle) > 0:
                cycles.append(cycle)
    return cycles


def _classify_cycles(cycle_lengths: List[int]) -> List[str]:
    """
    Classify each cycle as 'short' (≤2 nodes), 'medium' (3-4), or 'long' (≥5).
    In the educational context:
      - short cycles  = already-sorted adjacencies (trivially resolved)
      - medium cycles = normal rearrangements
      - long cycles   = complex, may require multiple reversals
    """
    classes = []
    for length in cycle_lengths:
        if length <= 2:
            classes.append('short')
        elif length <= 4:
            classes.append('medium')
        else:
            classes.append('long')
    return classes


def _detect_hurdle_like(cycles: List[List[int]]) -> int:
    """
    Simplified educational heuristic for hurdle-like structures.

    A pair of cycles is 'hurdle-like' if their node ranges interleave:
      cycle A spans [a_min, a_max] and cycle B spans [b_min, b_max]
      and a_min < b_min < a_max < b_max  (or the reverse)

    This is NOT mathematically rigorous HP hurdle detection — it's a visual
    heuristic that reliably identifies interleaved cycle pairs, which are
    educationally meaningful as "obstacles" requiring extra reversals.

    Returns: count of hurdle-like cycle pairs found.
    """
    hurdles = 0
    n = len(cycles)
    for i in range(n):
        for j in range(i+1, n):
            a_min, a_max = min(cycles[i]), max(cycles[i])
            b_min, b_max = min(cycles[j]), max(cycles[j])
            # Check interleaving
            if (a_min < b_min < a_max < b_max) or (b_min < a_min < b_max < a_max):
                hurdles += 1
    return hurdles


# ─── Demo ─────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    from genome import make_genome
    genes = ["COX1", "ND2", "CYTB", "ND4", "ND5"]
    g = make_genome(genes, [1, -1, 1, 1, -1])
    bp = count_breakpoints(g)
    print(f"Breakpoints: {bp}")
    graph = build_breakpoint_graph(g)
    print(f"Cycles: {graph['num_cycles']}")
    print(f"Cycle classes: {graph['cycle_classes']}")
    print(f"Hurdle-like structures: {graph['hurdle_count']}")
    print(f"Fortress: {graph['fortress_flag']}")
    print(f"Black edges: {graph['black_edges']}")
    print(f"Gray edges:  {graph['gray_edges']}")
