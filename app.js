/**
 * app.js — HP-Inspired Genome Rearrangement
 * 
 * All algorithms run client-side in JS (no server required).
 */

"use strict";

const GENES  = ["ATP6","ATP8","COX1","COX2","COX3","CYTB","ND1","ND2"];
const COLORS = {
  "COX1": "#4fffb0", "COX2": "#7b61ff", "COX3": "#4fffb0",
  "ND1":  "#ffc857", "ND2":  "#ffc857",
  "CYTB": "#ff6b8a", "ATP6": "#56c8ff", "ATP8": "#56c8ff",
  "A": "#4fffb0","B":"#7b61ff","C":"#ff6b8a","D":"#ffc857",
  "E":"#56c8ff","F":"#ff9f43","G":"#a29bfe","H":"#fd79a8",
};

const SPECIES_DATA = {
  "Human": { genome: [{name:"ATP6",o:1},{name:"ATP8",o:1},{name:"COX1",o:1},{name:"COX2",o:1},{name:"COX3",o:1},{name:"CYTB",o:1},{name:"ND1",o:1},{name:"ND2",o:1}], description: "Reference" },
  "Mouse": { genome: [{name:"ATP6",o:1},{name:"ATP8",o:1},{name:"ND1",o:-1},{name:"COX1",o:1},{name:"ND2",o:1},{name:"COX2",o:1},{name:"CYTB",o:1},{name:"COX3",o:-1}] },
  "Chicken": { genome: [{name:"ND1",o:1},{name:"COX1",o:1},{name:"CYTB",o:-1},{name:"ND2",o:1},{name:"COX2",o:1},{name:"ATP8",o:1},{name:"ATP6",o:-1},{name:"COX3",o:1}] },
  "Zebrafish": { genome: [{name:"COX2",o:-1},{name:"COX1",o:1},{name:"ND2",o:1},{name:"ND1",o:-1},{name:"ATP8",o:1},{name:"COX3",o:1},{name:"CYTB",o:1},{name:"ATP6",o:-1}] },
  "FruitFly": { genome: [{name:"ND2",o:1},{name:"COX1",o:1},{name:"ATP8",o:-1},{name:"ATP6",o:1},{name:"COX2",o:1},{name:"ND1",o:-1},{name:"COX3",o:1},{name:"CYTB",o:-1}] },
  "Frog": { genome: [{name:"COX3",o:-1},{name:"ATP6",o:1},{name:"COX2",o:1},{name:"ND2",o:1},{name:"CYTB",o:-1},{name:"COX1",o:1},{name:"ATP8",o:1},{name:"ND1",o:-1}] }
};

const SYNTHETIC_DATASETS = {
  "Greedy Trap α": { hint: "Greedy reduces BP fast but merges cycles. HP creates cycles.", genome: [{name:"A",o:1},{name:"B",o:1},{name:"F",o:1},{name:"E",o:1},{name:"G",o:-1},{name:"D",o:-1},{name:"C",o:-1},{name:"H",o:1}] },
  "Greedy Trap β": { hint: "HP does this in 1 step; Greedy takes 4.", genome: [{name:"F",o:1},{name:"D",o:1},{name:"C",o:-1},{name:"B",o:-1},{name:"A",o:-1},{name:"E",o:1},{name:"G",o:1},{name:"H",o:1}] },
  "Hurdle Pair": { hint: "Interleaved cycle structure.", genome: [{name:"A",o:-1},{name:"E",o:1},{name:"H",o:1},{name:"B",o:-1},{name:"F",o:-1},{name:"G",o:-1},{name:"D",o:-1},{name:"C",o:-1}] },
  "Nested Cycle": { hint: "Inner region protected by an outer cycle. Evaluates to h=0.", genome: [{name:"A",o:1},{name:"G",o:-1},{name:"F",o:-1},{name:"D",o:1},{name:"E",o:1},{name:"C",o:-1},{name:"B",o:-1},{name:"H",o:1}] },
  "Fortress Case": { hint: "Three interleaved hurdles require an 'opener' reversal.", genome: [{name:"C",o:1},{name:"H",o:1},{name:"G",o:-1},{name:"B",o:1},{name:"D",o:-1},{name:"F",o:1},{name:"A",o:-1},{name:"E",o:1}] },
  "Full Reversal": { hint: "Maximally scrambled.", genome: [{name:"H",o:-1},{name:"G",o:-1},{name:"F",o:-1},{name:"E",o:-1},{name:"D",o:-1},{name:"C",o:-1},{name:"B",o:-1},{name:"A",o:-1}] },
  "Orientation Chaos": { hint: "Alternating orientations.", genome: [{name:"A",o:1},{name:"B",o:-1},{name:"C",o:1},{name:"D",o:-1},{name:"E",o:1},{name:"F",o:-1},{name:"G",o:1},{name:"H",o:-1}] }
};

function cloneGenome(g) { return g.map(x => ({...x})); }
function genomesEqual(g1, g2) { return g1.length===g2.length && g1.every((x,i)=>x.name===g2[i].name && x.o===g2[i].o); }
function identityGenome(g) { return [...g].sort((a,b)=>a.name<b.name?-1:1).map(x=>({name:x.name,o:1})); }
function reverseSegment(genome, i, j) {
  const g = cloneGenome(genome);
  const seg = g.slice(i, j+1).reverse().map(x => ({name:x.name, o:-x.o}));
  g.splice(i, j-i+1, ...seg);
  return g;
}

function toSignedPerm(genome, reference) {
  const map = {}; reference.forEach((g,i) => map[g.name] = i+1);
  return genome.map(g => g.o * (map[g.name] || 1));
}

function bpVsTarget(genome, target) {
  const tp = toSignedPerm(target, target);
  const pos = {}; tp.forEach((v,i) => pos[v] = i);
  const cp = toSignedPerm(genome, target);
  const mapped = cp.map(v => pos[v] !== undefined ? pos[v] : -1);
  const ext = [-1, ...mapped, mapped.length];
  let bp = 0;
  for(let i=0; i<ext.length-1; i++) { if(ext[i+1]-ext[i] !== 1) bp++; }
  return bp;
}

// ─── Breakpoint Graph & Cycles ───────────────────────────────────────────────

function buildBreakpointGraph(genome, target) {
  const cp = toSignedPerm(genome, target);
  const tp = toSignedPerm(target, target);
  const n = cp.length;
  
  // Sentinel-extended nodes
  const srcNodes = [0];
  cp.forEach(g => { const k=Math.abs(g); srcNodes.push(g>0? 2*k-1 : 2*k); srcNodes.push(g>0? 2*k : 2*k-1); });
  srcNodes.push(2*n+1);

  const tgtNodes = [0];
  tp.forEach(g => { const k=Math.abs(g); tgtNodes.push(g>0? 2*k-1 : 2*k); tgtNodes.push(g>0? 2*k : 2*k-1); });
  tgtNodes.push(2*n+1);

  const bEdges=[], gEdges=[];
  for(let i=0; i<srcNodes.length-1; i+=2) bEdges.push([srcNodes[i], srcNodes[i+1]]);
  for(let i=0; i<tgtNodes.length-1; i+=2) gEdges.push([tgtNodes[i], tgtNodes[i+1]]);

  const adj = {};
  [...srcNodes, ...tgtNodes].forEach(v => adj[v] = []);
  bEdges.forEach(([u,v]) => { adj[u].push({c:'b',v}); adj[v].push({c:'b',v:u}); });
  gEdges.forEach(([u,v]) => { adj[u].push({c:'g',v}); adj[v].push({c:'g',v:u}); });

  const cycles = [];
  const vis = new Set();
  Object.keys(adj).forEach(k => {
    const start = parseInt(k);
    adj[start].forEach(edge => {
      if(edge.c !== 'b') return;
      const ek = [start, edge.v].sort().join('-') + 'b';
      if(vis.has(ek)) return;
      const cyc = [start];
      vis.add(ek);
      let cur = edge.v, last = 'b';
      while(cur !== start) {
        cyc.push(cur);
        const nextCol = last === 'b' ? 'g' : 'b';
        let moved = false;
        for(let e of adj[cur]) {
          if(e.c !== nextCol) continue;
          const k2 = [cur, e.v].sort().join('-') + nextCol;
          if(!vis.has(k2)) { vis.add(k2); cur=e.v; last=nextCol; moved=true; break; }
        }
        if(!moved) break;
      }
      if(cur === start && cyc.length>0) cycles.push(cyc);
    });
  });

  let hCount = 0;
  for(let i=0; i<cycles.length; i++) {
    for(let j=i+1; j<cycles.length; j++) {
      const aMin=Math.min(...cycles[i]), aMax=Math.max(...cycles[i]);
      const bMin=Math.min(...cycles[j]), bMax=Math.max(...cycles[j]);
      if((aMin<bMin && bMin<aMax && aMax<bMax) || (bMin<aMin && aMin<bMax && bMax<aMax)) hCount++;
    }
  }

  return { nodes: [...new Set([...srcNodes, ...tgtNodes])].sort((a,b)=>a-b), bEdges, gEdges, cycles, c: cycles.length, h: hCount, f: hCount>=3?1:0 };
}

// ─── Algorithms ──────────────────────────────────────────────────────────────

function greedySort(genome, target) {
  let cur = cloneGenome(genome), steps = [];
  while(!genomesEqual(cur, target) && steps.length<150) {
    let bestBP = bpVsTarget(cur, target), bestRev=null, bestG=null;
    for(let i=0; i<cur.length; i++) {
      for(let j=i; j<cur.length; j++) {
        const cand = reverseSegment(cur, i, j);
        const bp = bpVsTarget(cand, target);
        if(bp < bestBP) { bestBP = bp; bestRev = [i,j]; bestG = cand; }
      }
    }
    if(!bestRev) break;
    const cycBefore = buildBreakpointGraph(cur, target).c;
    const cycAfter = buildBreakpointGraph(bestG, target).c;
    steps.push({ step: steps.length+1, rev: bestRev, gBefore: cur, gAfter: bestG, bpBefore: bpVsTarget(cur, target), bpAfter: bestBP, cycBefore, cycAfter, dc: cycAfter-cycBefore, algo: 'Greedy' });
    cur = bestG;
  }
  return steps;
}

function hpSort(genome, target) {
  let cur = cloneGenome(genome), steps = [];
  while(!genomesEqual(cur, target) && steps.length<150) {
    let bestBP = bpVsTarget(cur, target), bestCyc = buildBreakpointGraph(cur, target).c;
    let bestRev = null, bestG = null;
    
    for(let i=0; i<cur.length; i++) {
      for(let j=i; j<cur.length; j++) {
        const cand = reverseSegment(cur, i, j);
        const bp = bpVsTarget(cand, target), cyc = buildBreakpointGraph(cand, target).c;
        if(cyc > bestCyc || (cyc === bestCyc && bp < bestBP)) { bestCyc=cyc; bestBP=bp; bestRev=[i,j]; bestG=cand; }
      }
    }
    if(!bestRev) {
      bestBP = bpVsTarget(cur, target);
      for(let i=0; i<cur.length; i++) {
        for(let j=i; j<cur.length; j++) {
          const cand = reverseSegment(cur, i, j), bp = bpVsTarget(cand, target);
          if(bp < bestBP) { bestBP=bp; bestRev=[i,j]; bestG=cand; }
        }
      }
      if(!bestRev) break;
    }
    const cycBefore = buildBreakpointGraph(cur, target).c, cycAfter = buildBreakpointGraph(bestG, target).c;
    steps.push({ step: steps.length+1, rev: bestRev, gBefore: cur, gAfter: bestG, bpBefore: bpVsTarget(cur, target), bpAfter: bestBP, cycBefore, cycAfter, dc: cycAfter-cycBefore, algo: 'HP' });
    cur = bestG;
  }
  return steps;
}

// ─── Rendering ───────────────────────────────────────────────────────────────

function geneColor(n) { return COLORS[n] || "#a0a8c0"; }

function makeChip(g, highlighted) {
  const span = document.createElement('span');
  span.className = `gene-chip ${g.o===1?'positive':'negative'} ${highlighted?'reversed':''}`;
  const c = geneColor(g.name);
  if(highlighted) { span.style.borderColor='#ffc857'; span.style.color='#ffc857'; span.style.background='rgba(255,200,87,0.18)'; }
  else { span.style.borderColor=c+'55'; span.style.color=c; span.style.background=c+'18'; }
  const ob = document.createElement('span'); ob.className='orientation-badge'; ob.textContent=g.o===1?'+':'−';
  span.appendChild(ob); span.appendChild(document.createTextNode(g.name));
  return span;
}

function renderTrack(container, genome, hr) {
  container.innerHTML = '';
  genome.forEach((g,i) => container.appendChild(makeChip(g, hr && i>=hr[0] && i<=hr[1])));
}

function updateDeltaBadge(el, dc) {
  el.className = `cycle-delta-badge ${dc>0?'delta-pos':dc===0?'delta-zero':'delta-neg'}`;
  el.textContent = `Δcycles = ${dc>0?'+':''}${dc}`;
}

// ─── Core UI Logic ───────────────────────────────────────────────────────────

let curSteps=[], curIdx=0, playInt=null, maxBP=1, maxCyc=1;

function showStep(idx) {
  if(!curSteps.length) return;
  document.getElementById('step-label').textContent = idx+1;
  document.getElementById('step-total').textContent = curSteps.length;
  const s = curSteps[idx];
  renderTrack(document.getElementById('track-before'), s.gBefore, s.rev);
  renderTrack(document.getElementById('track-after'), s.gAfter, s.rev);
  document.getElementById('rev-range').textContent = `[${s.gBefore[s.rev[0]].name} … ${s.gBefore[s.rev[1]].name}]`;
  updateDeltaBadge(document.getElementById('step-cycle-delta'), s.dc);
  document.getElementById('bp-bar-fill').style.width = Math.min(100,(s.bpAfter/maxBP)*100)+'%';
  document.getElementById('bp-count').textContent = s.bpAfter;
  document.getElementById('cyc-bar-fill').style.width = Math.min(100,(s.cycAfter/maxCyc)*100)+'%';
  document.getElementById('cyc-count').textContent = s.cycAfter;
  document.getElementById('done-badge').style.display = (idx===curSteps.length-1) ? 'block':'none';
}

function runVis() {
  const mode = document.querySelector('#source-mode-pills .active').dataset.mode;
  const algo = document.getElementById(mode==='organism' ? 'sel-algo' : 'sel-algo-synth').value;
  let src, tgt;
  if(mode === 'organism') {
    src = cloneGenome(SPECIES_DATA[document.getElementById('sel-source').value].genome);
    tgt = cloneGenome(SPECIES_DATA[document.getElementById('sel-target').value].genome);
  } else {
    const k = document.getElementById('sel-synthetic').value;
    src = cloneGenome(SYNTHETIC_DATASETS[k].genome);
    tgt = identityGenome(src);
  }

  const steps = algo === 'hp' ? hpSort(src, tgt) : greedySort(src, tgt);
  const initGraph = buildBreakpointGraph(src, tgt);
  
  document.getElementById('stats-row').style.display = 'grid';
  document.getElementById('stat-reversals').textContent = steps.length;
  document.getElementById('stat-bp-init').textContent = bpVsTarget(src, tgt);
  document.getElementById('stat-cycles-init').textContent = initGraph.c;
  document.getElementById('stat-hp').textContent = `b=${bpVsTarget(src, tgt)} c=${initGraph.c} h=${initGraph.h} f=${initGraph.f}`;

  if(!steps.length) {
    document.getElementById('genome-display').style.display = 'none';
    document.getElementById('done-badge').style.display = 'none';
    document.getElementById('no-steps-msg').style.display = 'block';
    return;
  }
  document.getElementById('no-steps-msg').style.display = 'none';
  document.getElementById('genome-display').style.display = 'block';
  
  curSteps=steps; curIdx=0; maxBP=bpVsTarget(src, tgt)||1; maxCyc=initGraph.c+steps.length;
  showStep(0);
}

// ─── SVG Breakpoint Graph ───
const svgNS = "http://www.w3.org/2000/svg";
const cycColors = ['#ff6b8a','#7b61ff','#4fffb0','#ffc857','#56c8ff','#ff9f43','#a29bfe'];

function renderGraph(graph, targetGenome) {
  const svg = document.getElementById('bp-graph-svg');
  svg.innerHTML = '';
  
  document.getElementById('gs-nodes').textContent = graph.nodes.length;
  document.getElementById('gs-black').textContent = graph.bEdges.length;
  document.getElementById('gs-gray').textContent = graph.gEdges.length;
  document.getElementById('gs-cycles').textContent = graph.c;
  document.getElementById('gs-hurdles').textContent = graph.h;

  const w = svg.clientWidth || 800, h = 420;
  const cx = w/2, cy = h/2, r = Math.min(w,h)/2 - 40;
  
  const nodes = graph.nodes;
  const n = nodes.length;
  const pos = {};
  
  // Arrange nodes in circle
  nodes.forEach((node, i) => {
    const angle = (i * 2 * Math.PI) / n - Math.PI/2;
    pos[node] = { x: cx + r * Math.cos(angle), y: cy + r * Math.sin(angle) };
  });

  const edgeMap = {};
  graph.cycles.forEach((cyc, idx) => {
    const color = cycColors[idx % cycColors.length];
    for(let i=0; i<cyc.length; i++) {
      const u = cyc[i], v = cyc[(i+1)%cyc.length];
      const key = [u,v].sort().join('-');
      edgeMap[key] = color;
    }
  });

  // Draw edges
  [...graph.gEdges, ...graph.bEdges].forEach((edge, isBlackIdx) => {
    const isBlack = isBlackIdx >= graph.gEdges.length;
    const [u,v] = edge;
    const line = document.createElementNS(svgNS, 'line');
    line.setAttribute('x1', pos[u].x); line.setAttribute('y1', pos[u].y);
    line.setAttribute('x2', pos[v].x); line.setAttribute('y2', pos[v].y);
    line.setAttribute('class', isBlack ? 'edge-black' : 'edge-gray');
    
    const cycCol = edgeMap[[u,v].sort().join('-')];
    if(cycCol) line.style.stroke = cycCol;
    
    svg.appendChild(line);
  });

  // Draw nodes
  nodes.forEach(node => {
    const g = document.createElementNS(svgNS, 'g');
    const circle = document.createElementNS(svgNS, 'circle');
    circle.setAttribute('cx', pos[node].x); circle.setAttribute('cy', pos[node].y);
    circle.setAttribute('r', 12);
    circle.setAttribute('class', 'node-circle');
    
    const text = document.createElementNS(svgNS, 'text');
    text.setAttribute('x', pos[node].x); text.setAttribute('y', pos[node].y);
    text.setAttribute('class', 'node-text');
    text.textContent = node;
    
    g.appendChild(circle); g.appendChild(text); svg.appendChild(g);
  });
}

function loadTabGraph() {
  const type = document.getElementById('graph-source-type').value;
  let src, tgt;
  if(type==='organism') {
    src = SPECIES_DATA[document.getElementById('graph-species').value].genome;
    tgt = SPECIES_DATA['Human'].genome;
  } else {
    src = SYNTHETIC_DATASETS[document.getElementById('graph-synth-select').value].genome;
    tgt = identityGenome(src);
  }
  const graph = buildBreakpointGraph(src, tgt);
  renderGraph(graph, tgt);
  
  // Formula
  document.getElementById('hpf-b').textContent = bpVsTarget(src, tgt);
  document.getElementById('hpf-c').textContent = graph.c;
  document.getElementById('hpf-h').textContent = graph.h;
  document.getElementById('hpf-f').textContent = graph.f;
  document.getElementById('hpf-d').textContent = Math.max(0, bpVsTarget(src,tgt) - graph.c + graph.h + graph.f);

  // Chart
  const gs = greedySort(src, tgt), hs = hpSort(src, tgt);
  drawChart(gs, hs, graph.c);
}

function drawChart(gs, hs, initC) {
  const canvas = document.getElementById('cycle-chart');
  const ctx = canvas.getContext('2d');
  const w = canvas.width = canvas.clientWidth, h = canvas.height = canvas.clientHeight;
  ctx.clearRect(0,0,w,h);
  
  const hCyc = [initC, ...hs.map(s=>s.cycAfter)];
  const gCyc = [initC, ...gs.map(s=>s.cycAfter)];
  const maxSteps = Math.max(hCyc.length, gCyc.length);
  const maxC = Math.max(...hCyc, ...gCyc);
  
  const padX = 30, padY = 30;
  
  // Grid
  ctx.strokeStyle = 'rgba(255,255,255,0.1)'; ctx.lineWidth = 1;
  ctx.beginPath();
  for(let i=0; i<=maxC; i++) { const y = h-padY - (i/maxC)*(h-padY*2); ctx.moveTo(padX,y); ctx.lineTo(w,y); }
  for(let i=0; i<maxSteps; i++) { const x = padX + (i/(maxSteps-1||1))*(w-padX*2); ctx.moveTo(x,h-padY); ctx.lineTo(x,0); }
  ctx.stroke();

  function plot(data, color) {
    ctx.strokeStyle = color; ctx.lineWidth = 3; ctx.beginPath();
    data.forEach((val, i) => {
      const x = padX + (i/(maxSteps-1||1))*(w-padX*2);
      const y = h-padY - (val/maxC)*(h-padY*2);
      if(i===0) ctx.moveTo(x,y); else ctx.lineTo(x,y);
    });
    ctx.stroke();
    data.forEach((val, i) => {
      const x = padX + (i/(maxSteps-1||1))*(w-padX*2);
      const y = h-padY - (val/maxC)*(h-padY*2);
      ctx.fillStyle = '#111520'; ctx.beginPath(); ctx.arc(x,y,4,0,Math.PI*2); ctx.fill();
      ctx.strokeStyle = color; ctx.stroke();
    });
  }
  
  plot(gCyc, '#56c8ff'); // Greedy
  plot(hCyc, '#4fffb0'); // HP
}

// ─── Compare Tab ───
function runCompare() {
  const src = SYNTHETIC_DATASETS[document.getElementById('cmp-synth-select').value].genome;
  const tgt = identityGenome(src);
  const gs = greedySort(src, tgt), hs = hpSort(src, tgt);
  
  document.getElementById('compare-result').style.display = 'block';
  document.getElementById('cmp-greedy-steps').textContent = gs.length;
  document.getElementById('cmp-hp-steps').textContent = hs.length;
  
  const wb = document.getElementById('cmp-winner-banner');
  wb.style.display = 'block';
  if(hs.length < gs.length) { wb.className='winner-banner glass winner-hp'; wb.textContent=`HP wins by ${gs.length-hs.length} fewer reversals!`; }
  else if(gs.length < hs.length) { wb.className='winner-banner glass winner-greedy'; wb.textContent=`Greedy wins by ${hs.length-gs.length} fewer reversals!`; }
  else { wb.className='winner-banner glass winner-tie'; wb.textContent='Both algorithms took the same number of steps.'; }

  const buildHtml = (steps) => `<table class="step-table"><thead><tr><th>Step</th><th>Range</th><th>Breakpoints</th><th>Cycles (Δ)</th></tr></thead><tbody>` + 
    steps.map(s => `<tr><td>${s.step}</td><td>[${s.gBefore[s.rev[0]].name}..${s.gBefore[s.rev[1]].name}]</td><td>${s.bpBefore}→${s.bpAfter}</td><td>${s.cycBefore}→${s.cycAfter} <span style="color:${s.dc>0?'var(--accent)':s.dc===0?'var(--accent4)':'var(--accent3)'}">(${s.dc>0?'+':''}${s.dc})</span></td></tr>`).join('') + `</tbody></table>`;
  
  document.getElementById('cmp-greedy-steps-table').innerHTML = buildHtml(gs);
  document.getElementById('cmp-hp-steps-table').innerHTML = buildHtml(hs);
  
  const initC = buildBreakpointGraph(src, tgt).c;
  const canvas = document.getElementById('compare-chart');
  canvas.width = canvas.clientWidth; canvas.height = canvas.clientHeight; // Reset
  // Re-use chart logic
  drawChartOn(canvas, gs, hs, initC);
}

function drawChartOn(canvas, gs, hs, initC) {
  const ctx = canvas.getContext('2d');
  const w = canvas.width, h = canvas.height;
  ctx.clearRect(0,0,w,h);
  const hCyc = [initC, ...hs.map(s=>s.cycAfter)];
  const gCyc = [initC, ...gs.map(s=>s.cycAfter)];
  const maxSteps = Math.max(hCyc.length, gCyc.length);
  const maxC = Math.max(...hCyc, ...gCyc);
  const padX = 30, padY = 20;
  
  function plot(data, color) {
    ctx.strokeStyle = color; ctx.lineWidth = 3; ctx.beginPath();
    data.forEach((val, i) => {
      const x = padX + (i/(maxSteps-1||1))*(w-padX*2);
      const y = h-padY - (val/maxC||1)*(h-padY*2);
      if(i===0) ctx.moveTo(x,y); else ctx.lineTo(x,y);
    });
    ctx.stroke();
  }
  plot(gCyc, '#56c8ff'); plot(hCyc, '#4fffb0');
}

// ─── Distance Matrix ───
function buildMatrix() {
  const c = document.getElementById('matrix-container'); c.innerHTML='';
  const sps = Object.keys(SPECIES_DATA);
  const table = document.createElement('table'); table.className='dist-table';
  let tHtml = `<thead><tr><th></th>${sps.map(s=>`<th>${s}</th>`).join('')}</tr></thead><tbody>`;
  
  sps.forEach(s1 => {
    tHtml += `<tr><th>${s1}</th>`;
    sps.forEach(s2 => {
      const d = s1===s2 ? 0 : hpSort(SPECIES_DATA[s1].genome, SPECIES_DATA[s2].genome).length;
      const cls = d===0 ? 'dist-self' : d<=2 ? 'dist-low' : d<=4 ? 'dist-mid' : 'dist-high';
      tHtml += `<td class="${cls}">${d}</td>`;
    });
    tHtml += `</tr>`;
  });
  table.innerHTML = tHtml + `</tbody>`;
  c.appendChild(table);
}


// ─── Wiring ───
document.querySelectorAll('.tab-btn').forEach(b => b.addEventListener('click', () => {
  document.querySelectorAll('.tab-btn').forEach(x=>x.classList.remove('active'));
  document.querySelectorAll('.tab-panel').forEach(x=>x.classList.remove('active'));
  b.classList.add('active');
  document.getElementById(`tab-${b.dataset.tab}`).classList.add('active');
  if(b.dataset.tab === 'matrix') buildMatrix();
  if(b.dataset.tab === 'graph') loadTabGraph();
  if(b.dataset.tab === 'compare') runCompare();
}));

document.querySelectorAll('.pill').forEach(b => b.addEventListener('click', () => {
  document.querySelectorAll('.pill').forEach(x=>x.classList.remove('active'));
  b.classList.add('active');
  const mode = b.dataset.mode;
  document.getElementById('ctrl-organism').style.display = mode==='organism' ? 'flex' : 'none';
  document.getElementById('ctrl-synthetic').style.display = mode==='synthetic' ? 'flex' : 'none';
  const hb = document.getElementById('synth-hint-banner');
  if(mode==='synthetic') {
    hb.style.display='flex';
    document.getElementById('synth-hint-text').textContent = SYNTHETIC_DATASETS[document.getElementById('sel-synthetic').value].hint;
  } else hb.style.display='none';
}));

document.getElementById('sel-synthetic').addEventListener('change', e => {
  document.getElementById('synth-hint-text').textContent = SYNTHETIC_DATASETS[e.target.value].hint;
});

// Init select options
window.onload = () => {
  const ss = document.getElementById('sel-synthetic'), gs = document.getElementById('graph-synth-select'), cs = document.getElementById('cmp-synth-select');
  [ss, gs, cs].forEach(el => el.innerHTML = Object.keys(SYNTHETIC_DATASETS).map(k => `<option value="${k}">${k}</option>`).join(''));
  
  document.getElementById('btn-run').onclick = runVis;
  document.getElementById('btn-run-synth').onclick = runVis;
  document.getElementById('btn-load-graph').onclick = loadTabGraph;
  document.getElementById('graph-source-type').onchange = e => {
    document.getElementById('graph-org-group').style.display = e.target.value==='organism'?'flex':'none';
    document.getElementById('graph-synth-group').style.display = e.target.value==='synthetic'?'flex':'none';
  };
  document.getElementById('btn-run-compare').onclick = runCompare;
  
  // Step nav
  ['btn-first','btn-prev','btn-next','btn-last'].forEach(id => {
    document.getElementById(id).onclick = () => {
      if(id==='btn-first') curIdx=0;
      else if(id==='btn-prev' && curIdx>0) curIdx--;
      else if(id==='btn-next' && curIdx<curSteps.length-1) curIdx++;
      else if(id==='btn-last') curIdx=curSteps.length-1;
      showStep(curIdx);
    };
  });
  document.getElementById('btn-play').onclick = function() {
    if(playInt) { clearInterval(playInt); playInt=null; this.textContent='▶ Play'; }
    else {
      this.textContent='⏸ Pause';
      playInt = setInterval(()=>{
        if(curIdx<curSteps.length-1) showStep(++curIdx);
        else { clearInterval(playInt); playInt=null; this.textContent='▶ Play'; }
      }, 1200);
    }
  };
};
