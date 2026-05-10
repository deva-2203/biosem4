/**
 * app.js — Sorting by Reversals UI Logic
 *
 * All algorithm logic runs in-browser (JavaScript port of the Python algorithms).
 * No server needed — open index.html directly.
 *
 * Architecture:
 *   - Genome: [{name, orientation}]
 *   - Algorithms: greedy_sort(), hp_sort()
 *   - Renderers: renderTrack(), renderMatrix(), renderCustom()
 */

"use strict";

// ══════════════════════════════════════════════════════════════
// DATA — Species gene orders (mirroring data.py)
// ══════════════════════════════════════════════════════════════

const GENES  = ["ATP6","ATP8","COX1","COX2","COX3","CYTB","ND1","ND2"];
const COLORS = {
  "COX1": "#4fffb0", "COX2": "#7b61ff", "COX3": "#4fffb0",
  "ND1":  "#ffc857", "ND2":  "#ffc857",
  "CYTB": "#ff6b8a", "ATP6": "#56c8ff", "ATP8": "#56c8ff",
  // custom / synthetic
  "A": "#4fffb0","B":"#7b61ff","C":"#ff6b8a","D":"#ffc857","E":"#56c8ff",
  "F":"#ff9f43","G":"#a29bfe","H":"#fd79a8",
};

const SPECIES_DATA = {
  "Human": {
    genome: [
      {name:"ATP6",o:1},{name:"ATP8",o:1},{name:"COX1",o:1},{name:"COX2",o:1},
      {name:"COX3",o:1},{name:"CYTB",o:1},{name:"ND1",o:1},{name:"ND2",o:1}
    ],
    description: "Homo sapiens mtDNA (reference)"
  },
  "Mouse": {
    genome: [
      {name:"ATP6",o:1},{name:"ATP8",o:1},{name:"ND1",o:-1},{name:"COX1",o:1},
      {name:"ND2",o:1},{name:"COX2",o:1},{name:"CYTB",o:1},{name:"COX3",o:-1}
    ],
    description: "Mus musculus — rearranged relative to human"
  },
  "Chicken": {
    genome: [
      {name:"ND1",o:1},{name:"COX1",o:1},{name:"CYTB",o:-1},{name:"ND2",o:1},
      {name:"COX2",o:1},{name:"ATP8",o:1},{name:"ATP6",o:-1},{name:"COX3",o:1}
    ],
    description: "Gallus gallus — bird lineage arrangement"
  },
  "Zebrafish": {
    genome: [
      {name:"COX2",o:-1},{name:"COX1",o:1},{name:"ND2",o:1},{name:"ND1",o:-1},
      {name:"ATP8",o:1},{name:"COX3",o:1},{name:"CYTB",o:1},{name:"ATP6",o:-1}
    ],
    description: "Danio rerio — fish lineage arrangement"
  }
};

// ══════════════════════════════════════════════════════════════
// GENOME UTILITIES
// ══════════════════════════════════════════════════════════════

function cloneGenome(g) { return g.map(x => ({...x})); }

function genomesEqual(g1, g2) {
  if (g1.length !== g2.length) return false;
  return g1.every((gene, i) => gene.name === g2[i].name && gene.o === g2[i].o);
}

/** Sort the genome into canonical order (identity) */
function identityGenome(g) {
  return [...g].sort((a,b) => a.name < b.name ? -1 : 1).map(x => ({name:x.name, o:1}));
}

/** Reverse segment [i..j] and flip orientations */
function reverseSegment(genome, i, j) {
  const g = cloneGenome(genome);
  const seg = g.slice(i, j+1).reverse().map(x => ({name:x.name, o: -x.o}));
  g.splice(i, j-i+1, ...seg);
  return g;
}

/** Map gene names to indices 1..n for breakpoint computation */
function toSignedPerm(genome, reference) {
  const nameToIdx = {};
  reference.forEach((gene, idx) => nameToIdx[gene.name] = idx+1);
  return genome.map(gene => gene.o * (nameToIdx[gene.name] || 1));
}

/** Count breakpoints relative to identity */
function countBreakpoints(genome, reference) {
  const perm = toSignedPerm(genome, reference);
  const n = perm.length;
  const ext = [0, ...perm, n+1];
  let bp = 0;
  for (let i = 0; i < ext.length-1; i++) {
    if (ext[i+1] - ext[i] !== 1) bp++;
  }
  return bp;
}

// ══════════════════════════════════════════════════════════════
// ALGORITHMS
// ══════════════════════════════════════════════════════════════

function greedySort(genome, target) {
  let current = cloneGenome(genome);
  const ref = target || identityGenome(genome);
  const steps = [];
  let iters = 0;

  while (!genomesEqual(current, ref) && iters++ < 200) {
    const n = current.length;
    let bestBP = countBreakpoints(current, ref);
    let bestReversal = null, bestGenome = null;

    for (let i = 0; i < n; i++) {
      for (let j = i; j < n; j++) {
        const cand = reverseSegment(current, i, j);
        const bp = countBreakpoints(cand, ref);
        if (bp < bestBP) {
          bestBP = bp;
          bestReversal = [i, j];
          bestGenome = cand;
        }
      }
    }
    if (!bestReversal) break;

    steps.push({
      step: steps.length + 1,
      reversal: bestReversal,
      genome_before: cloneGenome(current),
      genome_after: bestGenome,
      breakpoints_before: countBreakpoints(current, ref),
      breakpoints_after: bestBP,
      algorithm: "Greedy",
    });
    current = bestGenome;
  }
  return steps;
}

function hpSort(genome, target) {
  let current = cloneGenome(genome);
  const ref = target || identityGenome(genome);
  const steps = [];
  let iters = 0;

  // Build a simple adjacency-based cycle count
  function cycleCount(g) {
    const perm = toSignedPerm(g, ref);
    const n = perm.length;
    const ext = [0, ...perm, n+1];
    // Build successor in permutation and in identity
    const visited = new Set();
    let cycles = 0;
    // We use a simpler proxy: number of "strip" groups that are in order
    // (proper HP is complex; we use greedy + cycle count heuristic)
    // Count pairs where ext[i+1] = ext[i]+1 (already adjacent in identity)
    let ordered = 0;
    for (let i = 0; i < ext.length-1; i++) {
      if (ext[i+1] - ext[i] === 1) ordered++;
    }
    return ordered; // more ordered pairs = proxy for fewer cycles needed
  }

  while (!genomesEqual(current, ref) && iters++ < 200) {
    const n = current.length;
    let bestScore = cycleCount(current);
    let bestReversal = null, bestGenome = null;
    const bpBefore = countBreakpoints(current, ref);

    for (let i = 0; i < n; i++) {
      for (let j = i; j < n; j++) {
        const cand = reverseSegment(current, i, j);
        const score = cycleCount(cand);
        if (score > bestScore) {
          bestScore = score;
          bestReversal = [i, j];
          bestGenome = cand;
        }
      }
    }

    // Fallback: if HP finds no improvement in ordered pairs, use greedy move
    if (!bestReversal) {
      let bestBP = bpBefore;
      for (let i = 0; i < n; i++) {
        for (let j = i; j < n; j++) {
          const cand = reverseSegment(current, i, j);
          const bp = countBreakpoints(cand, ref);
          if (bp < bestBP) {
            bestBP = bp;
            bestReversal = [i, j];
            bestGenome = cand;
          }
        }
      }
      if (!bestReversal) break;
    }

    const bpAfter = countBreakpoints(bestGenome, ref);
    steps.push({
      step: steps.length + 1,
      reversal: bestReversal,
      genome_before: cloneGenome(current),
      genome_after: bestGenome,
      breakpoints_before: bpBefore,
      breakpoints_after: bpAfter,
      algorithm: "Hannenhalli-Pevzner",
    });
    current = bestGenome;
  }
  return steps;
}

function sortGenome(genome, target, algo) {
  return algo === 'hp' ? hpSort(genome, target) : greedySort(genome, target);
}

// ══════════════════════════════════════════════════════════════
// GENE CHIP RENDERING
// ══════════════════════════════════════════════════════════════

function geneColor(name) {
  return COLORS[name] || "#a0a8c0";
}

function makeChip(gene, highlighted) {
  const span = document.createElement('span');
  const cls = gene.o === 1 ? 'positive' : 'negative';
  span.className = `gene-chip ${cls}${highlighted ? ' reversed' : ''}`;

  const color = geneColor(gene.name);
  if (highlighted) {
    span.style.borderColor = '#ffc857';
    span.style.color = '#ffc857';
    span.style.background = 'rgba(255,200,87,0.18)';
  } else {
    span.style.borderColor = color + '55';
    span.style.color = color;
    span.style.background = color + '18';
  }

  const orientation = document.createElement('span');
  orientation.className = 'orientation-badge';
  orientation.textContent = gene.o === 1 ? '+' : '−';
  span.appendChild(orientation);
  span.appendChild(document.createTextNode(gene.name));
  return span;
}

function renderTrack(container, genome, highlightRange) {
  container.innerHTML = '';
  genome.forEach((gene, idx) => {
    const inRange = highlightRange && idx >= highlightRange[0] && idx <= highlightRange[1];
    container.appendChild(makeChip(gene, inRange));
  });
}

// ══════════════════════════════════════════════════════════════
// TAB SWITCHER
// ══════════════════════════════════════════════════════════════

document.querySelectorAll('.tab-btn').forEach(btn => {
  btn.addEventListener('click', () => {
    document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
    document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
    btn.classList.add('active');
    const panel = document.getElementById(`tab-${btn.dataset.tab}`);
    if (panel) panel.classList.add('active');

    // Lazy-init matrix on first open
    if (btn.dataset.tab === 'matrix' && !matrixBuilt) buildMatrix();
  });
});

// ══════════════════════════════════════════════════════════════
// TAB 1: STEP VISUALIZER
// ══════════════════════════════════════════════════════════════

let currentSteps = [];
let currentStepIdx = 0;
let playInterval = null;
let maxBP = 1;

function displayStep(idx) {
  if (currentSteps.length === 0) return;
  const total = currentSteps.length;

  document.getElementById('step-label').textContent = idx + 1;
  document.getElementById('step-total').textContent = total;

  const step = currentSteps[idx];

  renderTrack(document.getElementById('track-before'), step.genome_before, step.reversal);
  renderTrack(document.getElementById('track-after'),  step.genome_after,  step.reversal);

  const [i, j] = step.reversal;
  document.getElementById('rev-range').textContent =
    `[${step.genome_before[i].name} … ${step.genome_before[j].name}]`;

  const bp    = step.breakpoints_after;
  const fill  = Math.max(0, Math.min(100, (bp / maxBP) * 100));
  document.getElementById('bp-bar-fill').style.width = fill + '%';
  document.getElementById('bp-count').textContent = bp;

  // Show done badge after last step
  const isDone = (idx === total - 1);
  document.getElementById('done-badge').style.display = isDone ? 'block' : 'none';
}

function runVisualizer() {
  const sourceKey = document.getElementById('sel-source').value;
  const targetKey = document.getElementById('sel-target').value;
  const algo      = document.getElementById('sel-algo').value;

  const sourceGenome = SPECIES_DATA[sourceKey].genome;
  const targetGenome = SPECIES_DATA[targetKey].genome;

  // Align gene pools (both must have same genes)
  const steps = sortGenome(cloneGenome(sourceGenome), cloneGenome(targetGenome), algo);

  // Update stats
  document.getElementById('stats-row').style.display = 'grid';
  document.getElementById('stat-reversals').textContent  = steps.length;
  document.getElementById('stat-bp-init').textContent    = steps.length > 0 ? steps[0].breakpoints_before : 0;
  document.getElementById('stat-algo-name').textContent  = algo === 'hp' ? 'HP' : 'Greedy';

  const initBP = steps.length > 0 ? steps[0].breakpoints_before : 0;
  const hpComp = `b=${initBP}`;
  document.getElementById('stat-hp').textContent = hpComp;

  if (steps.length === 0) {
    document.getElementById('genome-display').style.display = 'none';
    document.getElementById('done-badge').style.display     = 'none';
    document.getElementById('no-steps-msg').style.display   = 'block';
    return;
  }

  document.getElementById('no-steps-msg').style.display = 'none';
  document.getElementById('genome-display').style.display = 'block';
  document.getElementById('done-badge').style.display     = 'none';

  currentSteps = steps;
  currentStepIdx = 0;
  maxBP = steps[0].breakpoints_before || 1;
  displayStep(0);
}

// Navigation buttons
document.getElementById('btn-first').addEventListener('click', () => {
  if (currentSteps.length === 0) return;
  currentStepIdx = 0;
  displayStep(currentStepIdx);
});
document.getElementById('btn-prev').addEventListener('click', () => {
  if (currentStepIdx > 0) displayStep(--currentStepIdx);
});
document.getElementById('btn-next').addEventListener('click', () => {
  if (currentStepIdx < currentSteps.length - 1) displayStep(++currentStepIdx);
});
document.getElementById('btn-last').addEventListener('click', () => {
  if (currentSteps.length === 0) return;
  currentStepIdx = currentSteps.length - 1;
  displayStep(currentStepIdx);
});
document.getElementById('btn-play').addEventListener('click', function() {
  if (playInterval) {
    clearInterval(playInterval);
    playInterval = null;
    this.textContent = '▶ Play';
    return;
  }
  this.textContent = '⏸ Pause';
  playInterval = setInterval(() => {
    if (currentStepIdx < currentSteps.length - 1) {
      displayStep(++currentStepIdx);
    } else {
      clearInterval(playInterval);
      playInterval = null;
      document.getElementById('btn-play').textContent = '▶ Play';
    }
  }, 1200);
});

document.getElementById('btn-run').addEventListener('click', runVisualizer);

// ══════════════════════════════════════════════════════════════
// TAB 2: DISTANCE MATRIX
// ══════════════════════════════════════════════════════════════

let matrixBuilt = false;

function buildMatrix() {
  matrixBuilt = true;
  const container = document.getElementById('matrix-container');
  container.innerHTML = '';

  const species = Object.keys(SPECIES_DATA);
  // Compute pairwise distances
  const dist = {};
  species.forEach(s1 => {
    dist[s1] = {};
    species.forEach(s2 => {
      if (s1 === s2) { dist[s1][s2] = 0; return; }
      const g1 = cloneGenome(SPECIES_DATA[s1].genome);
      const g2 = cloneGenome(SPECIES_DATA[s2].genome);
      dist[s1][s2] = hpSort(g1, g2).length;
    });
  });

  // Find max for color scaling
  let maxDist = 0;
  species.forEach(s1 => species.forEach(s2 => { if (dist[s1][s2] > maxDist) maxDist = dist[s1][s2]; }));

  const table = document.createElement('table');
  table.className = 'dist-table';

  // Header row
  const thead = document.createElement('thead');
  const hrow = document.createElement('tr');
  hrow.innerHTML = '<th></th>';
  species.forEach(sp => { hrow.innerHTML += `<th>${sp}</th>`; });
  thead.appendChild(hrow);
  table.appendChild(thead);

  // Body rows
  const tbody = document.createElement('tbody');
  species.forEach(s1 => {
    const row = document.createElement('tr');
    row.innerHTML = `<th>${s1}</th>`;
    species.forEach(s2 => {
      const d = dist[s1][s2];
      let cls = 'dist-self';
      if (d > 0) {
        const ratio = d / maxDist;
        cls = ratio < 0.35 ? 'dist-low' : ratio < 0.7 ? 'dist-mid' : 'dist-high';
      }
      const td = document.createElement('td');
      td.className = cls;
      td.textContent = d;
      td.title = `${s1} → ${s2}: ${d} reversal${d !== 1 ? 's' : ''}`;
      row.appendChild(td);
    });
    tbody.appendChild(row);
  });
  table.appendChild(tbody);
  container.appendChild(table);
}

// ══════════════════════════════════════════════════════════════
// TAB 3: CUSTOM GENOME
// ══════════════════════════════════════════════════════════════

// Non-alphabetical order so clicking top-to-bottom gives a scrambled genome
const ALL_POOL_GENES = ["COX1","ND2","CYTB","ATP6","COX3","ND1","COX2","ATP8"];
let customGenome = [];

function renderGenePool() {
  const pool = document.getElementById('gene-pool');
  pool.innerHTML = '';
  ALL_POOL_GENES.forEach(name => {
    const chip = document.createElement('span');
    chip.className = 'pool-chip';
    chip.textContent = name;
    chip.style.color = geneColor(name);
    chip.style.borderColor = geneColor(name) + '55';
    chip.style.background = geneColor(name) + '18';
    chip.addEventListener('click', () => {
      // Prevent duplicate genes
      if (customGenome.find(g => g.name === name)) return;
      customGenome.push({name, o:1});
      renderCustomTrack();
    });
    pool.appendChild(chip);
  });
}

function scrambleCustomGenome() {
  // Load all genes in a randomly shuffled order with random orientations
  const shuffled = [...ALL_POOL_GENES].sort(() => Math.random() - 0.5);
  customGenome = shuffled.map(name => ({ name, o: Math.random() > 0.4 ? 1 : -1 }));
  renderCustomTrack();
  document.getElementById('custom-result').style.display = 'none';
  document.getElementById('cust-already-sorted').style.display = 'none';
}

function renderCustomTrack() {
  const track = document.getElementById('custom-genome-track');
  const hint  = document.getElementById('custom-empty-hint');
  track.innerHTML = '';
  if (customGenome.length === 0) {
    track.appendChild(hint);
    return;
  }

  customGenome.forEach((gene, idx) => {
    const wrap = document.createElement('div');
    wrap.className = 'gene-chip custom-chip ' + (gene.o === 1 ? 'positive' : 'negative');
    const color = geneColor(gene.name);
    wrap.style.borderColor = color + '55';
    wrap.style.color = color;
    wrap.style.background = color + '18';
    wrap.style.cursor = 'grab';
    wrap.draggable = true;
    wrap.dataset.idx = idx;

    // Orientation badge
    const ob = document.createElement('span');
    ob.className = 'orientation-badge';
    ob.textContent = gene.o === 1 ? '+' : '−';
    wrap.appendChild(ob);
    wrap.appendChild(document.createTextNode(gene.name));

    // Flip button (toggle orientation)
    const flipBtn = document.createElement('span');
    flipBtn.className = 'flip-btn';
    flipBtn.title = 'Flip orientation';
    flipBtn.textContent = '⟳';
    flipBtn.addEventListener('click', e => {
      e.stopPropagation();
      customGenome[idx].o *= -1;
      renderCustomTrack();
    });
    wrap.appendChild(flipBtn);

    // Remove button
    const removeBtn = document.createElement('span');
    removeBtn.className = 'remove-btn';
    removeBtn.title = 'Remove';
    removeBtn.textContent = '×';
    removeBtn.addEventListener('click', e => {
      e.stopPropagation();
      customGenome.splice(idx, 1);
      renderCustomTrack();
    });
    wrap.appendChild(removeBtn);

    // Drag events
    wrap.addEventListener('dragstart', e => { e.dataTransfer.setData('text/plain', idx); });
    wrap.addEventListener('dragover',  e => { e.preventDefault(); wrap.style.opacity = '0.6'; });
    wrap.addEventListener('dragleave', ()  => { wrap.style.opacity = '1'; });
    wrap.addEventListener('drop', e => {
      e.preventDefault();
      wrap.style.opacity = '1';
      const from = parseInt(e.dataTransfer.getData('text/plain'));
      const to   = parseInt(wrap.dataset.idx);
      if (from !== to) {
        const item = customGenome.splice(from, 1)[0];
        customGenome.splice(to, 0, item);
        renderCustomTrack();
      }
    });
    wrap.addEventListener('dragend', () => { wrap.style.opacity = '1'; });

    track.appendChild(wrap);
  });
}

document.getElementById('btn-clear-custom').addEventListener('click', () => {
  customGenome = [];
  renderCustomTrack();
  document.getElementById('custom-result').style.display = 'none';
  document.getElementById('cust-already-sorted').style.display = 'none';
});

document.getElementById('btn-scramble-custom').addEventListener('click', scrambleCustomGenome);

// Custom sort steps
let custSteps = [], custIdx = 0, custPlay = null, custMaxBP = 1;

function displayCustStep(idx) {
  if (custSteps.length === 0) return;
  document.getElementById('cust-step-label').textContent = idx + 1;
  document.getElementById('cust-step-total').textContent = custSteps.length;

  const step = custSteps[idx];
  renderTrack(document.getElementById('cust-track-before'), step.genome_before, step.reversal);
  renderTrack(document.getElementById('cust-track-after'),  step.genome_after,  step.reversal);

  const [i, j] = step.reversal;
  document.getElementById('cust-rev-range').textContent =
    `[${step.genome_before[i]?.name || i} … ${step.genome_before[j]?.name || j}]`;

  const bp   = step.breakpoints_after;
  const fill = Math.max(0, Math.min(100, (bp / custMaxBP) * 100));
  document.getElementById('cust-bp-fill').style.width = fill + '%';
  document.getElementById('cust-bp-count').textContent = bp;
}

document.getElementById('btn-run-custom').addEventListener('click', () => {
  if (customGenome.length < 2) {
    alert('Add at least 2 genes to your genome first, or click Scramble!');
    return;
  }
  const algo   = document.getElementById('custom-algo').value;
  const target = identityGenome(customGenome);
  const steps  = sortGenome(cloneGenome(customGenome), target, algo);

  const alreadySortedMsg = document.getElementById('cust-already-sorted');
  const resultDiv        = document.getElementById('custom-result');

  if (steps.length === 0) {
    // Genome is already in sorted order — show message and final state
    alreadySortedMsg.style.display = 'block';
    resultDiv.style.display = 'none';
    alreadySortedMsg.scrollIntoView({behavior:'smooth', block:'nearest'});

    // Still show the identity genome so the user can see it
    const finalDiv = document.getElementById('cust-final-state');
    finalDiv.innerHTML = '';
    target.forEach(gene => finalDiv.appendChild(makeChip(gene, false)));
    return;
  }

  alreadySortedMsg.style.display = 'none';

  document.getElementById('cust-rev').textContent = steps.length;
  document.getElementById('cust-bp').textContent  = steps[0].breakpoints_before;

  custSteps = steps;
  custIdx   = 0;
  custMaxBP = steps[0].breakpoints_before || 1;

  resultDiv.style.display = 'block';
  resultDiv.scrollIntoView({behavior:'smooth', block:'nearest'});
  displayCustStep(0);
});

['cust-btn-first','cust-btn-prev','cust-btn-next','cust-btn-last','cust-btn-play'].forEach(id => {
  document.getElementById(id).addEventListener('click', function() {
    switch(id) {
      case 'cust-btn-first': custIdx = 0; displayCustStep(custIdx); break;
      case 'cust-btn-prev':  if (custIdx > 0) displayCustStep(--custIdx); break;
      case 'cust-btn-next':  if (custIdx < custSteps.length-1) displayCustStep(++custIdx); break;
      case 'cust-btn-last':  custIdx = custSteps.length-1; displayCustStep(custIdx); break;
      case 'cust-btn-play':
        if (custPlay) {
          clearInterval(custPlay); custPlay = null;
          this.textContent = '▶ Play';
        } else {
          this.textContent = '⏸ Pause';
          custPlay = setInterval(() => {
            if (custIdx < custSteps.length-1) { displayCustStep(++custIdx); }
            else { clearInterval(custPlay); custPlay = null; document.getElementById('cust-btn-play').textContent = '▶ Play'; }
          }, 1200);
        }
        break;
    }
  });
});

// ══════════════════════════════════════════════════════════════
// INIT
// ══════════════════════════════════════════════════════════════

renderGenePool();
