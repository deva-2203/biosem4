const fs = require('fs');
const jsdom = require('jsdom');
const { JSDOM } = jsdom;
const html = fs.readFileSync('index.html', 'utf8');
const dom = new JSDOM(html, { runScripts: "dangerously" });

const originalConsoleLog = console.log;
dom.window.console.log = function(...args) {
  originalConsoleLog.apply(console, args);
};

let scriptCode = fs.readFileSync('app.js', 'utf8');
scriptCode = scriptCode.replace(
  'for(let e of adj[cur]) {',
  'if (!adj[cur]) console.log("CRASH IMMINENT! cur:", cur, "adj[cur]:", adj[cur]); for(let e of adj[cur]) {'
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
