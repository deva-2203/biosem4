const fs = require('fs');
const jsdom = require('jsdom');
const { JSDOM } = jsdom;
const html = fs.readFileSync('index.html', 'utf8');
const dom = new JSDOM(html, { runScripts: "dangerously" });

// Wrap console.log to catch values right before error
const originalConsoleLog = console.log;
dom.window.console.log = function(...args) {
  originalConsoleLog.apply(console, args);
};

let scriptCode = fs.readFileSync('app.js', 'utf8');
scriptCode = scriptCode.replace(
  'const adj = {};',
  'console.log("srcNodes length:", srcNodes.length, "values:", srcNodes); console.log("tgtNodes length:", tgtNodes.length, "values:", tgtNodes); const adj = {};'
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
