// Convergence page: run the meshes k x 2k, k = 2..(chosen), one per fresh instance of lap_convergence in
// worker.js; parse each result row and draw the table and the error against N.
const NUM = '([-+0-9.Ee]+)';
// "  3 x  6    4608   14  6.72E-15  4027   8.05E-06   1.06E-05     4.85     0.19     5.97"
const ROW = new RegExp(`^\\s*(\\d+)\\s+x\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)\\s+${NUM}\\s+(\\d+)\\s+${NUM}\\s+${NUM}\\s+${NUM}\\s+${NUM}\\s+${NUM}\\s*$`);

const $ = (id) => document.getElementById(id);
const key = (mp, np) => `${mp}x${np}`;
const label = (mp, np) => `${mp}×${np}`;

const state = {
  meshes: [],           // [mp, np] of the current plan
  results: new Map(),   // key -> {mp, np, N, its, maxErr, relErr, seconds}
  pending: [],
  current: null,
  started: 0,
  worker: null,
};

// Meshes k x 2k, k = 2..mpmax.
function sequence(mpmax) {
  const out = [];
  for (let k = 2; k <= mpmax; k++) out.push([k, 2 * k]);
  return out;
}

// Rough wasm run time of one mesh in seconds, fitted to the measured runs (2x4 .. 6x12).
const estimate = (mp, np) => {
  const N = 256 * mp * np;
  return 7.5 + 8.5e-4 * N + 1.0e-8 * N * N;
};

function readPlan() {
  return { meshes: sequence(Number($('upto').value)) };
}

function showPlan() {
  const plan = readPlan();
  const el = $('plan');
  const names = plan.meshes.map(([a, b]) => label(a, b));
  const shown = names.length > 6 ? [...names.slice(0, 3), '…', ...names.slice(-2)] : names;
  const seconds = plan.meshes.reduce((t, [a, b]) => t + estimate(a, b), 0);
  const time = seconds < 90 ? `${Math.round(seconds / 5) * 5} seconds` : `${(seconds / 60).toFixed(1)} minutes`;
  el.textContent = `Runs ${shown.join(', ')}: ${names.length} meshes, about ${time}.`;
  return plan;
}

function setStatus(text, mode = '') {
  $('status').className = `status ${mode}`;
  $('status-text').textContent = text;
}

function setRunning(running) {
  $('run').disabled = running;
  $('stop').disabled = !running;
  $('upto').disabled = running;
}

function log(text) {
  const pre = $('log');
  pre.textContent += `${text}\n`;
  pre.scrollTop = pre.scrollHeight;
}

function getWorker() {
  if (!state.worker) {
    state.worker = new Worker('worker.js');
    state.worker.onmessage = onWorkerMessage;
    state.worker.onerror = (event) => fail(event.message || 'worker error');
  }
  return state.worker;
}

function startNext() {
  state.current = state.pending.shift() || null;
  render();
  if (!state.current) {
    setRunning(false);
    setStatus('Done.');
    return;
  }
  const [mp, np] = state.current;
  state.started = performance.now();
  setStatus(`${label(mp, np)}: starting`, 'running');
  getWorker().postMessage({ program: 'lap_convergence', args: [mp, np] });
}

function onWorkerMessage({ data }) {
  if (data.type === 'line') {
    const text = data.text;
    log(text);
    if (text.startsWith('# ') && state.current) {
      const [mp, np] = state.current;
      const phase = text.slice(2).replace(/^\d+ x \d+ panels, /, '');
      setStatus(`${label(mp, np)}: ${phase}`, 'running');
    }
    const m = text.match(ROW);
    if (m) {
      const [mp, np] = [Number(m[1]), Number(m[2])];
      state.results.set(key(mp, np), {
        mp, np, N: Number(m[3]), its: Number(m[4]), maxErr: Number(m[7]), relErr: Number(m[8]), seconds: null,
      });
    }
  } else if (data.type === 'done') {
    const [mp, np] = data.args;
    const r = state.results.get(key(mp, np));
    if (r) r.seconds = (performance.now() - state.started) / 1000;
    startNext();
  } else if (data.type === 'error') {
    fail(`${label(data.args[0], data.args[1])}: ${data.message}`);
  }
}

function stopWorker() {
  if (state.worker) state.worker.terminate();
  state.worker = null;
}

function fail(message) {
  stopWorker();
  state.pending = [];
  state.current = null;
  setRunning(false);
  setStatus(message, 'error');
  render();
}

function run() {
  const plan = showPlan();
  stopWorker();
  state.meshes = plan.meshes;
  state.results = new Map();
  state.pending = plan.meshes.slice();
  $('log').textContent = '';
  setRunning(true);
  startNext();
}

function stop() {
  stopWorker();
  state.pending = [];
  state.current = null;
  setRunning(false);
  setStatus('Stopped.');
  render();
}

const fmtE = (x) => x.toExponential(1);

function render() {
  renderTable();
  renderPlot();
}

function renderTable() {
  const queued = new Set(state.pending.map(([a, b]) => key(a, b)));
  const rows = state.meshes.map(([mp, np]) => {
    const k = key(mp, np);
    const r = state.results.get(k);
    const N = (256 * mp * np).toLocaleString('en-US');
    if (r) {
      return `<tr><td>${label(mp, np)}</td><td>${N}</td><td>${r.its}</td><td>${fmtE(r.maxErr)}</td>
        <td>${fmtE(r.relErr)}</td><td>${r.seconds == null ? '…' : `${r.seconds.toFixed(1)} s`}</td></tr>`;
    }
    const isCurrent = state.current && key(...state.current) === k;
    const note = isCurrent ? 'running…' : queued.has(k) ? 'queued' : '–';
    return `<tr><td>${label(mp, np)}</td><td>${N}</td><td class="pending" colspan="4">${note}</td></tr>`;
  });
  $('rows').innerHTML = rows.join('') ||
    '<tr><td class="pending" colspan="6" style="text-align:left">No results yet.</td></tr>';
}

const SUP = { '-': '⁻', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' };
const pow10 = (e) => `10${String(e).split('').map((c) => SUP[c]).join('')}`;

function renderPlot() {
  const W = 520, H = 340, L = 58, R = 16, T = 18, B = 46;
  const meshes = state.meshes.length ? state.meshes : sequence(8);
  const Ns = meshes.map(([a, b]) => 256 * a * b);
  const xmin = Math.log10(Math.min(...Ns)) - 0.08, xmax = Math.log10(Math.max(...Ns)) + 0.08;
  const done = [...state.results.values()].sort((a, b) => a.N - b.N);
  const errs = done.map((r) => Math.log10(Math.max(r.maxErr, 1e-16)));
  let ymin = Math.min(-12, ...errs.map((e) => Math.floor(e)));
  let ymax = Math.max(-2, ...errs.map((e) => Math.ceil(e)));
  if ((ymax - ymin) % 2) ymin -= 1;
  const X = (n) => L + (Math.log10(n) - xmin) / (xmax - xmin) * (W - L - R);
  const Y = (v) => T + (ymax - Math.log10(Math.max(v, 1e-16))) / (ymax - ymin) * (H - T - B);
  const parts = [];
  for (let e = ymin; e <= ymax; e += 2) {
    parts.push(`<line class="gridline" x1="${L}" x2="${W - R}" y1="${Y(10 ** e)}" y2="${Y(10 ** e)}"/>`);
    parts.push(`<text x="${L - 8}" y="${Y(10 ** e) + 4}" text-anchor="end">${pow10(e)}</text>`);
  }
  const ticks = [1000, 2000, 5000, 10000, 20000, 50000].filter((n) => Math.log10(n) >= xmin && Math.log10(n) <= xmax);
  for (const n of ticks) {
    parts.push(`<line class="gridline" x1="${X(n)}" x2="${X(n)}" y1="${T}" y2="${H - B}"/>`);
    parts.push(`<text x="${X(n)}" y="${H - B + 18}" text-anchor="middle">${n.toLocaleString('en-US')}</text>`);
  }
  parts.push(`<line class="axis" x1="${L}" x2="${W - R}" y1="${H - B}" y2="${H - B}"/>`);
  parts.push(`<line class="axis" x1="${L}" x2="${L}" y1="${T}" y2="${H - B}"/>`);
  parts.push(`<text x="${(L + W - R) / 2}" y="${H - 8}" text-anchor="middle">N (surface nodes)</text>`);
  if (done.length > 1) {
    const d = done.map((r, i) => `${i ? 'L' : 'M'}${X(r.N).toFixed(1)},${Y(r.maxErr).toFixed(1)}`).join('');
    parts.push(`<path class="s1" d="${d}"/>`);
  }
  for (const r of done) {
    parts.push(`<circle class="s1p" cx="${X(r.N)}" cy="${Y(r.maxErr)}" r="4.5"><title>${label(r.mp, r.np)}: max error ${fmtE(r.maxErr)}</title></circle>`);
    parts.push(`<text class="lbl" x="${X(r.N)}" y="${Y(r.maxErr) - 10}" text-anchor="middle">${label(r.mp, r.np)}</text>`);
  }
  $('plot').innerHTML = parts.join('');
}

$('run').addEventListener('click', run);
$('stop').addEventListener('click', stop);
$('upto').addEventListener('change', () => {
  showPlan();
  if (!state.current && !state.results.size) { state.meshes = readPlan().meshes; render(); }
});
state.meshes = readPlan().meshes;
showPlan();
render();
