const fs = require('fs');
const jsdom = require('jsdom');
const { JSDOM } = jsdom;
const html = fs.readFileSync('index.html', 'utf8');
const dom = new JSDOM(html, { runScripts: "dangerously" });

let scriptCode = fs.readFileSync('app.js', 'utf8');
scriptCode = scriptCode.replace(
  'Object.keys(adj).forEach(k => {',
  `let bad = false;
   Object.keys(adj).forEach(k => {
     adj[k].forEach(e => { if (e.v === undefined) { bad = true; console.log("BAD EDGE in adj[" + k + "]:", e); } });
   });
   if (!bad) console.log("No bad edges found.");
   Object.keys(adj).forEach(k => {`
);
const scriptEl = dom.window.document.createElement('script');
scriptEl.textContent = scriptCode;
dom.window.document.body.appendChild(scriptEl);

dom.window.addEventListener('load', () => {
    try {
        const btn = dom.window.document.getElementById('btn-run');
        if (btn) btn.click();
    } catch (e) {}
});
