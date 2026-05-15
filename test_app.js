const fs = require('fs');
const jsdom = require('jsdom');
const { JSDOM } = jsdom;
const html = fs.readFileSync('index.html', 'utf8');
const dom = new JSDOM(html, { runScripts: "dangerously" });
let scriptCode = fs.readFileSync('app.js', 'utf8');
scriptCode = scriptCode.replace(
  'const initGraph = buildBreakpointGraph(src, tgt);',
  'console.log("src:", src); console.log("tgt:", tgt); const initGraph = buildBreakpointGraph(src, tgt);'
).replace(
  'const tp = toSignedPerm(target, target);',
  'console.log("cp:", cp); const tp = toSignedPerm(target, target); console.log("tp:", tp);'
).replace(
  'const adj = {};',
  'console.log("srcNodes:", srcNodes); console.log("tgtNodes:", tgtNodes); const adj = {};'
);
const scriptEl = dom.window.document.createElement('script');
scriptEl.textContent = scriptCode;
dom.window.document.body.appendChild(scriptEl);

dom.window.addEventListener('load', () => {
    try {
        const btn = dom.window.document.getElementById('btn-run');
        if (btn) btn.click();
    } catch (e) {
        console.error("Error:", e);
    }
});
