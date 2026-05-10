# 🧬 Sorting by Reversals — Genome Rearrangement Explorer

> A complete bioinformatics project implementing the Hannenhalli-Pevzner algorithm  
> to compute evolutionary distances between species based on mitochondrial gene order.

---

## Table of Contents

1. [The Biological Problem](#1-the-biological-problem)
2. [What Is a Genome?](#2-what-is-a-genome)
3. [Mitochondrial Gene Order](#3-mitochondrial-gene-order)
4. [Chromosomal Reversals (Inversions)](#4-chromosomal-reversals-inversions)
5. [Signed Permutations](#5-signed-permutations)
6. [The Reversal Operation](#6-the-reversal-operation)
7. [Breakpoints](#7-breakpoints)
8. [The Breakpoint Graph](#8-the-breakpoint-graph)
9. [Cycles in the Breakpoint Graph](#9-cycles-in-the-breakpoint-graph)
10. [The HP Distance Formula](#10-the-hp-distance-formula)
11. [The Greedy Algorithm](#11-the-greedy-algorithm)
12. [The Hannenhalli-Pevzner Algorithm](#12-the-hannenhalli-pevzner-algorithm)
13. [Hurdles and Fortresses](#13-hurdles-and-fortresses)
14. [The Distance Matrix and Phylogenetics](#14-the-distance-matrix-and-phylogenetics)
15. [Walking Through a Full Example](#15-walking-through-a-full-example)
16. [Project Structure](#16-project-structure)
17. [How to Run](#17-how-to-run)
18. [References](#18-references)

---

## 1. The Biological Problem

When two species share a common ancestor and then diverge over millions of years, their
genomes do not just accumulate point mutations (changes to individual DNA base pairs).
Large-scale **chromosomal rearrangements** also occur, where entire blocks of genes get
cut out and re-inserted in a different position or orientation.

One of the most studied types of rearrangement is the **inversion** (also called a
**reversal**): a contiguous segment of DNA is excised, flipped 180°, and re-inserted.
This flipping reverses both the order of genes in the segment AND the strand of DNA each
gene sits on.

The **Sorting by Reversals** problem asks:

> Given two genomes A and B with the same set of genes in different orders,  
> what is the **minimum** number of reversals required to transform A into B?

This minimum count is called the **reversal distance** between the two genomes, and it
serves as a quantitative measure of evolutionary divergence. The fewer reversals needed,
the more recently the two species shared a common ancestor. This principle is used to
build **phylogenetic trees** — evolutionary family trees — for bacteria, mitochondria,
and chloroplast genomes.

---

## 2. What Is a Genome?

A genome is the complete set of genetic information of an organism, encoded in DNA.
DNA is a double-stranded molecule: two complementary strands wound in a double helix.
Genes — functional units of heredity — sit along these strands.

Key points relevant to this project:

- Genes have a **direction**: they are read from a specific end (5' to 3') on one strand.
- When a segment of DNA is inverted, genes that were on the forward strand are now on
  the reverse strand, and vice versa. Their **orientation** flips.
- In this project, `+` means a gene is in its forward (normal) orientation,
  and `−` means it has been inverted to the reverse complement orientation.

---

## 3. Mitochondrial Gene Order

We use **mitochondrial (mt) genomes** as our data source because:

1. **Small and compact** — mitochondrial genomes are ~16,000 base pairs vs. ~3 billion
   for the human nuclear genome. They contain only ~37 genes.
2. **Highly conserved gene content** — all vertebrates share essentially the same set
   of mitochondrial genes (COX1, COX2, ND1, CYTB, etc.), making cross-species comparison
   straightforward.
3. **Rearrangements are informative** — mtDNA rearranges infrequently enough that
   each rearrangement is likely a unique evolutionary event, making the order highly
   informative for phylogenetics.
4. **Well-studied** — thousands of mitochondrial genomes are publicly available in
   databases like NCBI GenBank.

### Genes used in this project

| Gene   | Full name                            | Function                                          |
|--------|--------------------------------------|---------------------------------------------------|
| COX1   | Cytochrome c oxidase subunit 1       | Electron transport chain (Complex IV)             |
| COX2   | Cytochrome c oxidase subunit 2       | Electron transport chain (Complex IV)             |
| COX3   | Cytochrome c oxidase subunit 3       | Electron transport chain (Complex IV)             |
| ND1    | NADH dehydrogenase subunit 1         | Electron transport chain (Complex I)              |
| ND2    | NADH dehydrogenase subunit 2         | Electron transport chain (Complex I)              |
| CYTB   | Cytochrome b                         | Electron transport chain (Complex III)            |
| ATP6   | ATP synthase subunit 6               | ATP production (Complex V)                        |
| ATP8   | ATP synthase subunit 8               | ATP production (Complex V)                        |

All of these genes encode proteins involved in **oxidative phosphorylation** — the
biochemical process that generates most of a cell's ATP (energy currency).

---

## 4. Chromosomal Reversals (Inversions)

A **chromosomal inversion** is a rearrangement where a segment of DNA is reversed
end-to-end within the chromosome. Here is what happens mechanistically:

```
Original chromosome:
  ← ← ← ← ← ← ← ← ← ← ← ← ← ← (direction of reading)
  [A]  [B]  [C]  [D]  [E]  [F]

Step 1: Two double-strand breaks occur flanking segment [C][D]:
  [A]  [B]  | [C]  [D] |  [E]  [F]
             ↑ break    ↑ break

Step 2: The excised segment flips 180°:
  Original:  [C] →→→ [D]
  Flipped:   [D̄] ←←← [C̄]
  (where D̄ means D on the opposite strand, i.e., reverse complement)

Step 3: Re-ligation:
  [A]  [B]  [D̄]  [C̄]  [E]  [F]
```

In gene-order notation with signs:

```
Before:  +A  +B  +C  +D  +E  +F
Reverse segment [C, D]:
After:   +A  +B  −D  −C  +E  +F
```

Notice: the segment is reversed in ORDER (D comes before C now), and each gene's
orientation FLIPS (both become negative).

### Why do inversions happen?

Inversions arise from errors in **DNA repair** and **recombination**:
- During double-strand break repair, the cell's machinery sometimes re-joins the
  broken ends in the wrong orientation.
- **Inverted repeats** (palindromic sequences) can cause the DNA to fold back on itself,
  leading to intrastrand recombination.

In mitochondria, inversions are thought to be relatively rare events — which is why
they are so useful as phylogenetic markers.

---

## 5. Signed Permutations

To work with gene orders mathematically, we represent a genome as a **signed permutation**.

A **permutation** is an arrangement of a set of elements in some order.
A **signed permutation** assigns a `+` or `−` sign to each element, indicating orientation.

### Formal definition

Given n genes labelled 1 through n, a signed permutation is a sequence:

```
π = (π₁, π₂, ..., πₙ)
```

where each πᵢ ∈ {−n, ..., −1, +1, ..., +n} and |π₁|, |π₂|, ..., |πₙ| is some
permutation of {1, 2, ..., n}.

### Identity permutation

The **identity permutation** is:

```
ι = (+1, +2, +3, +4, ..., +n)
```

It represents the reference genome (all genes in sorted order, all on the forward strand).
The goal of Sorting by Reversals is to find the minimum number of reversals that
transform a given permutation π into the identity ι.

### Example with DNA gene names

For genes {COX1, COX2, CYTB} where COX1=1, COX2=2, CYTB=3:

```
Human (reference):  +COX1  +COX2  +CYTB   →   (+1, +2, +3)
Mouse variant:      +COX1  −CYTB  +COX2   →   (+1, −3, +2)
```

---

## 6. The Reversal Operation

A **reversal** ρ(i, j) applied to permutation π reverses the subarray from position i
to position j (inclusive) and flips the sign of every element in that subarray.

### Formal definition

```
ρ(i,j)(π) = (π₁, ..., πᵢ₋₁, −πⱼ, −πⱼ₋₁, ..., −πᵢ₊₁, −πᵢ, πⱼ₊₁, ..., πₙ)
```

### Step-by-step example

```
π   =  +1  −3  +2  +4  −5

Apply ρ(1, 3)  →  segment indices 1 to 3 (0-indexed: positions 1,2,3):
Segment:        [−3, +2, +4]
Reversed:       [+4, +2, −3]   ← order reversed
Signs flipped:  [−4, −2, +3]   ← each sign negated

Result:  +1  −4  −2  +3  −5
```

In DNA terms:

```
Before:  +COX1  −CYTB  +COX2  +ND1  −ND2
Reversal of positions [1..3]:
After:   +COX1  −ND1   −COX2  +CYTB  −ND2
```

The three central genes have been flipped and reversed in order.

---

## 7. Breakpoints

A **breakpoint** is a position in a permutation where two adjacent genes are NOT
adjacent (and in the same relative direction) in the identity permutation.

### Formal definition

Given permutation π = (π₁, π₂, ..., πₙ), we define an **extended permutation**:

```
π̄ = (π₀, π₁, π₂, ..., πₙ, πₙ₊₁)
where π₀ = 0 and πₙ₊₁ = n+1 (sentinel values)
```

A **breakpoint** exists between positions i and i+1 in π̄ if:

```
π̄[i+1]  ≠  π̄[i] + 1
```

In other words: positions i and i+1 are NOT a consecutive pair in the identity.

### Why breakpoints matter

- **No breakpoints** = the permutation IS the identity = 0 reversals needed.
- **Every reversal can eliminate at most 2 breakpoints** (one at each end of the
  reversed segment). So:

```
reversal_distance ≥ breakpoints / 2
```

This gives us a lower bound on the reversal distance.

### Example

```
π̄ = (0, +1, −3, +2, +4, −5, 6)
         ↑         ↑    ↑    ↑
Check each adjacent pair:
  (0, +1):   1 - 0 = 1   ✓ not a breakpoint
  (+1, -3):  -3 - 1 ≠ 1  ✗ BREAKPOINT
  (-3, +2):  +2 - (-3) ≠ 1  ✗ BREAKPOINT
  (+2, +4):  4 - 2 ≠ 1  ✗ BREAKPOINT
  (+4, -5):  -5 - 4 ≠ 1  ✗ BREAKPOINT
  (-5, 6):   6 - (-5) ≠ 1  ✗ BREAKPOINT

Total breakpoints = 5
```

---

## 8. The Breakpoint Graph

The **breakpoint graph** is the core mathematical structure that makes the
Hannenhalli-Pevzner algorithm possible. It was introduced by Hannenhalli and Pevzner
in their landmark 1995 paper.

### Construction

Each gene g is represented by **two nodes**: a **tail node** (gₜ) and a **head node** (gₕ).

For a gene with index k:
- Tail node = 2k − 1
- Head node = 2k

The sign of a gene determines which node is "entered" and which is "exited" when
reading left to right:
- **+g**: enters at tail (2k−1), exits at head (2k)
- **−g**: enters at head (2k), exits at tail (2k−1)

Two types of edges are drawn:

#### Black edges (source genome adjacencies)

Connect the "right endpoint" of one gene to the "left endpoint" of the next gene,
as they appear in the source permutation.

For the extended permutation with sentinels (0 at start, 2n+1 at end):
- The left sentinel contributes node 0
- The right sentinel contributes node 2n+1
- Between adjacent genes gᵢ and gᵢ₊₁: the right-node of gᵢ connects to the left-node of gᵢ₊₁

#### Gray edges (target/identity genome adjacencies)

Same construction, but using the **identity permutation** (+1, +2, ..., +n) as the
source of adjacency information.

### Biological meaning

- **Black edges** = adjacencies that EXIST in the source genome
- **Gray edges** = adjacencies that SHOULD EXIST in the target genome
- The graph tells us how far the source is from the target by measuring how many
  black edges "disagree" with gray edges

---

## 9. Cycles in the Breakpoint Graph

The breakpoint graph consists of **alternating cycles**: paths that alternate between
black and gray edges and eventually return to their starting node.

### Why alternating cycles?

From any node, exactly one black edge and one gray edge leave it (because every gene
endpoint participates in exactly one adjacency in each genome). This means the graph
decomposes into edge-disjoint **alternating cycles** — cycles that alternate black-gray-black-gray.

### The fundamental theorem

Let:
- **b** = number of breakpoints  
- **c** = number of alternating cycles in the breakpoint graph

Then the **reversal distance** is:

```
d(π) = b - c    (for unsigned permutations, no orientations)
```

For **signed permutations** (with gene orientations), the formula gains extra terms
(see Section 10).

### Intuition

- Each "good" reversal (one that helps sort the genome) increases the cycle count by 1
  and decreases the breakpoint count by 2, leaving d = b - c unchanged in net... wait,
  let us be precise:

  A good reversal:  b → b−2,  c → c+1,  so d = (b−2) − (c+1) = b−c−3... 

  Actually: d always decreases by 1 per reversal. The formula tracks this correctly
  because each good reversal converts one cycle into two cycles, gaining c by 1,
  and removes two breakpoints, so b−c decreases by 1 overall.

- A cycle with only 2 edges (length-2 cycle) represents a "strip" — a segment of the
  permutation already in the correct relative order. Long cycles represent more tangled
  regions needing more reversals to untangle.

### Example of cycles

```
Identity:  (+1, +2, +3, +4)
Source:    (+1, −3, +2, +4)

Breakpoint graph has nodes: 0, 1,2 (gene1), 3,4 (gene2), 5,6 (gene3), 7,8 (gene4), 9

Black edges from source:
  (0, 1): sentinel→gene1_tail
  (2, 6): gene1_head → gene3_head  (because gene3 is negative, so −3 enters at head=6)
  (5, 3): gene3_tail → gene2_tail  (because gene2 is positive, so +2 enters at tail=3)
  (4, 7): gene2_head → gene4_tail
  (8, 9): gene4_head → sentinel

Gray edges from identity:
  (0,1): 0→1
  (2,3): gene1_head → gene2_tail
  (4,5): gene2_head → gene3_tail
  (6,7): gene3_head → gene4_tail
  (8,9): gene4_head → 9

Cycles: Tracing alternating paths gives the cycle decomposition.
```

---

## 10. The HP Distance Formula

For **signed permutations** (where gene orientations matter), the breakpoint graph
construction is extended to track orientations, and additional structures called
**hurdles** and **fortresses** appear.

The full Hannenhalli-Pevzner formula is:

```
d(π) = b(π) − c(π) + h(π) + f(π)
```

Where:
- **b(π)** = number of breakpoints
- **c(π)** = number of alternating cycles in the breakpoint graph
- **h(π)** = number of hurdles (see Section 13)
- **f(π)** = 1 if the permutation is a fortress, 0 otherwise

For most practical genomes (without hurdles), this simplifies to:

```
d(π) = b − c
```

### Signed vs. unsigned

The reason signed permutations need more terms is that a gene's **orientation** creates
interactions between cycles that don't exist in the unsigned case. A gene oriented
backward (−) creates an "oriented" cycle in the graph, which can be resolved more
easily. Unoriented cycles require extra reversals and may create hurdles.

---

## 11. The Greedy Algorithm

The **Greedy Breakpoint Reduction** algorithm is a simple but effective approach to
sorting by reversals. It is a **2-approximation**: it uses at most 2× the optimal
number of reversals.

### Algorithm

```
function GREEDY_SORT(π):
  while π ≠ identity:
    best_bp = count_breakpoints(π)
    best_reversal = None
    
    for i from 0 to n-1:
      for j from i to n-1:
        candidate = apply_reversal(π, i, j)
        bp = count_breakpoints(candidate)
        if bp < best_bp:
          best_bp = bp
          best_reversal = (i, j)
    
    if best_reversal is None:
      break   # stuck — no single reversal reduces breakpoints
    
    π = apply_reversal(π, best_reversal)
  
  return list_of_steps
```

### Properties

| Property | Value |
|---|---|
| Approximation ratio | 2 (uses at most 2× optimal reversals) |
| Time per step | O(n²) reversal evaluations |
| Total time | O(n³) in worst case |
| Optimality | Not guaranteed |
| Best for | Quick estimates, educational demos |

### Why it's not optimal

Consider this permutation: `(+1, +3, +2, +4)`

The greedy algorithm might reach a state where NO single reversal reduces breakpoints,
even though 2 reversals can reach identity. It gets "stuck." The HP algorithm handles
this correctly.

---

## 12. The Hannenhalli-Pevzner Algorithm

The HP algorithm, published by Sridhar Hannenhalli and Pavel Pevzner in 1995, was a
breakthrough: the **first polynomial-time algorithm** to compute the exact reversal
distance for signed permutations.

### Core insight

Not all reversals are equal. The HP algorithm classifies each possible reversal as:

1. **Good reversal**: increases the cycle count by 1, thus decreasing the reversal
   distance by 1. This is the ideal move.
2. **Neutral reversal**: doesn't change the cycle count.
3. **Bad reversal**: decreases the cycle count (makes things worse).

A **good reversal** acts on a single cycle of the breakpoint graph, splitting it into
two cycles. This is exactly the kind of reversal we want at each step.

### Algorithm sketch

```
function HP_SORT(π, target):
  build breakpoint graph G of π relative to target
  
  while π ≠ target:
    find a reversal ρ that increases cycle_count(G) by 1
    
    if no such reversal exists:
      handle hurdles (see Section 13)
    
    apply ρ to π
    update G
  
  return list_of_steps
```

### Finding a good reversal

Given a cycle C in the breakpoint graph, a reversal "cuts" two black edges of C and
replaces them with new gray edges, splitting C into two cycles. The reversal is
determined by which pair of black edges within C we cut.

For an **oriented cycle** (one that contains at least one oriented black edge — arising
from a negative gene), a good reversal always exists within the cycle.
For an **unoriented cycle**, no good reversal exists within the cycle; these require
special treatment (hurdles).

---

## 13. Hurdles and Fortresses

These are the two additional structural features that appear in signed permutations
and are captured by the h and f terms in the HP formula.

### Hurdles

A **hurdle** is an unoriented cycle in the breakpoint graph that "spans" (interleaves
with) only other unoriented cycles, but not over any oriented cycle.

Think of hurdles as "roadblocks" — they cannot be resolved by a simple good move.
Each hurdle requires **one extra reversal** beyond what b−c would predict.

Formally, the interleaving relation between cycles partitions the unoriented cycles
into a tree structure. A hurdle is a leaf or isolated node in this tree.

### Fortresses

A **fortress** is a special configuration where ALL unoriented cycles are hurdles,
AND there are an odd number of them. Fortresses require **one additional extra reversal**
beyond the hurdles count.

```
h(π) = number of hurdles
f(π) = 1 if π is a fortress, else 0
```

In practice, hurdles and fortresses are relatively rare in biological sequences,
so the formula often reduces to d = b − c.

### Why do hurdles exist?

Hurdles arise from the interaction between gene orientations and the cycle structure.
An unoriented cycle means that the genes within it are all in the "wrong" orientation
relative to each other in a way that no single reversal can simultaneously fix both
the order and the orientation. An extra "orienting" reversal is needed first.

---

## 14. The Distance Matrix and Phylogenetics

When we compute the pairwise reversal distance between multiple species, we get a
**distance matrix** — a symmetric table where each cell [i][j] contains the minimum
number of reversals between species i and species j.

### Example (from this project)

|          | Human | Mouse | Chicken | Zebrafish |
|----------|-------|-------|---------|-----------|
| Human    | 0     | 2     | 4       | 5         |
| Mouse    | 2     | 0     | 4       | 5         |
| Chicken  | 4     | 4     | 0       | 3         |
| Zebrafish| 5     | 5     | 3       | 0         |

### Reading the matrix

- **Human–Mouse = 2**: Mammals are very closely related; their mitochondrial gene
  arrangements differ by only ~2 reversals. This is consistent with their divergence
  ~90 million years ago (Mya).
- **Human–Zebrafish = 5**: Fish and tetrapods diverged ~450 Mya; more reversals have
  accumulated.
- **Chicken–Zebrafish = 3**: Both are non-mammalian vertebrates, more similar to each
  other than to mammals in mtDNA arrangement.

### From distance matrix to phylogenetic tree

Using algorithms like **Neighbor Joining (NJ)** or **UPGMA**, a distance matrix can
be converted into a phylogenetic tree. The tree represents the hypothesized evolutionary
history of the species:

```
              ┌── Human
         ┌────┤
         │    └── Mouse
─────────┤
         │    ┌── Chicken
         └────┤
              └── Zebrafish
```

This tree is consistent with known vertebrate phylogeny:
- Mammals (Human + Mouse) form one clade
- Zebrafish and Chicken are more distantly related to mammals

### Reversal distance vs. other distance metrics

| Metric | Data used | Pros | Cons |
|---|---|---|---|
| Reversal distance | Gene order | Captures large-scale rearrangements | Computationally hard for unsigned |
| Kimura distance | DNA sequences | Well-understood statistics | Only captures point mutations |
| Edit distance | Protein sequences | Useful for conserved proteins | Ignores structural rearrangements |
| Synteny blocks | Whole genome | Captures translocations too | Complex to compute |

For mitochondrial genomes, reversal distance is particularly powerful because:
1. mtDNA rarely undergoes translocations or transpositions (other rearrangement types)
2. Gene content is nearly identical across vertebrates
3. Each reversal event is likely independent (low homoplasy)

---

## 15. Walking Through a Full Example

Let's sort `Mouse → Human` step by step.

### Starting state

```
Human (target):  +ATP6  +ATP8  +COX1  +COX2  +COX3  +CYTB  +ND1  +ND2
Mouse (source):  +ATP6  +ATP8  −ND1   +COX1  +ND2   +COX2  +CYTB  −COX3
```

### Step 1: Count breakpoints

The mouse genome has several breakpoints relative to human (positions where consecutive
genes are not consecutive in the human arrangement). Let's say there are 7 breakpoints.

### Step 2: Build the breakpoint graph

Each gene gets two nodes. Black edges connect adjacencies in Mouse; gray edges connect
adjacencies in Human. The graph has several alternating cycles.

### Step 3: Find a good reversal (HP)

Look for a reversal that increases the cycle count by 1. Suppose reversing the segment
`[ND1 … COX1]` (positions 2–3 in Mouse) achieves this:

```
Before: +ATP6  +ATP8  −ND1  +COX1  +ND2  +COX2  +CYTB  −COX3
Reversal [ND1..COX1]:  reverse [−ND1, +COX1] → [−COX1, +ND1]
After:  +ATP6  +ATP8  −COX1  +ND1   +ND2  +COX2  +CYTB  −COX3
```

Breakpoints reduced: 7 → 5. Cycles increased by 1.

### Step 4: Continue

Repeat — find the next good reversal. Perhaps reverse `[ND2 … COX2]`:

```
Before: +ATP6  +ATP8  −COX1  +ND1  +ND2  +COX2  +CYTB  −COX3
Reversal [ND2..COX2]: reverse [+ND2, +COX2] → [−COX2, −ND2]
After:  +ATP6  +ATP8  −COX1  +ND1  −COX2  −ND2  +CYTB  −COX3
```

Breakpoints: 5 → 3.

### Step 5, 6, ...: Final steps

Continue applying good reversals. After all steps:

```
Final: +ATP6  +ATP8  +COX1  +COX2  +COX3  +CYTB  +ND1  +ND2  ✓
```

This matches the Human (target) genome. The algorithm found the minimum path.

### Summary of the example

```
Step 0 (Mouse):   +ATP6 +ATP8 −ND1 +COX1 +ND2 +COX2 +CYTB −COX3    [7 BP]
Step 1:            +ATP6 +ATP8 −COX1 +ND1 +ND2 +COX2 +CYTB −COX3   [5 BP]
Step 2:            +ATP6 +ATP8 −COX1 +ND1 −COX2 −ND2 +CYTB −COX3   [3 BP]
Step 3:            +ATP6 +ATP8 +COX1 +COX2 −ND2 −ND1 +CYTB −COX3   [2 BP]
...
Step N (Human):    +ATP6 +ATP8 +COX1 +COX2 +COX3 +CYTB +ND1 +ND2   [0 BP]
```

---

## 16. Project Structure

```
Bio Project/
│
├── index.html          ← Main UI (4 tabs: Visualizer, Matrix, Custom, Info)
├── style.css           ← Dark glassmorphism design
├── app.js              ← Browser-side algorithm + interactive logic
│
├── genome.py           ← DNA segment representation + reversal operation
├── breakpoint.py       ← Breakpoint counting + breakpoint graph construction
├── algorithms.py       ← Greedy and HP sorting algorithms (Python)
├── data.py             ← Species gene order data (Human, Mouse, Chicken, Zebrafish)
├── main.py             ← Run to generate output/data.json
│
├── output/
│   └── data.json       ← Pre-computed results for the UI
│
└── README.md           ← This file
```

### Data flow

```
data.py ──→ main.py ──→ output/data.json
                                │
genome.py ──→ algorithms.py ─┘
breakpoint.py ──┘

index.html + style.css + app.js  ←── serves from localhost:8080
     │
     └──→ reads output/data.json (or computes in browser via app.js)
```

---

## 17. How to Run

### Prerequisites

- Python 3.8+
- A modern web browser (Chrome, Firefox, Edge)

### Step 1: Generate the data (optional — UI works without this)

```powershell
cd "d:\Semester 4\Bio\Bio Project"
python main.py
```

This produces `output/data.json` with pre-computed distances and reversal steps.

### Step 2: Start the local server

```powershell
cd "d:\Semester 4\Bio\Bio Project"
python -m http.server 8080
```

### Step 3: Open in browser

Navigate to: **http://localhost:8080**

> ⚠️ Do NOT open `index.html` by double-clicking — it must be served via the
> local server for Google Fonts and all features to work correctly.

### Using the UI

| Tab | What to do |
|---|---|
| **Step Visualizer** | Select source and target species, pick algorithm, click ▶ Run, then step through reversals |
| **Distance Matrix** | Click the tab — matrix is computed automatically |
| **Custom Genome** | Click genes or hit 🎲 Scramble, then ▶ Sort to watch it sort |
| **How It Works** | Read the in-app explanation of the biology and algorithm |

---

## 18. References

1. **Hannenhalli, S. & Pevzner, P.A. (1995)**  
   *Transforming cabbage into turnip: polynomial algorithm for sorting signed permutations by reversals.*  
   ACM Symposium on Theory of Computing (STOC), pp. 178–189.

2. **Bader, D.A., Moret, B.M.E. & Yan, M. (2001)**  
   *A linear-time algorithm for computing inversion distance between signed permutations with an experimental study.*  
   Journal of Computational Biology, 8(5), 483–491.

3. **Pevzner, P.A. (2000)**  
   *Computational Molecular Biology: An Algorithmic Approach.*  
   MIT Press. (Chapter 10 covers genome rearrangements in detail.)

4. **Bergeron, A., Mixtacki, J. & Stoye, J. (2006)**  
   *A unifying view of genome rearrangements.*  
   Algorithms in Bioinformatics, WABI 2006, LNCS 4175, pp. 163–173.

5. **NCBI Organelle Genome Resources**  
   https://www.ncbi.nlm.nih.gov/genome/organelle/  
   Source of real mitochondrial genome sequences.

6. **Human mitochondrial genome (NC_012920)**  
   https://www.ncbi.nlm.nih.gov/nuccore/NC_012920

7. **Mouse mitochondrial genome (NC_005089)**  
   https://www.ncbi.nlm.nih.gov/nuccore/NC_005089

---

*Built for BIO Semester 4 · Python + HTML/CSS/JavaScript · Hannenhalli-Pevzner Algorithm*
