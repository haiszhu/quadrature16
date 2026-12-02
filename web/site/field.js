// Interior field page: run lap_field in worker.js, then draw the torus panels and the interior targets
// of examples/run_figure2_w16.m as dots colored by log10|u - u_exact| or u, in an orthographic view that
// can be rotated by dragging (painter's order: farthest first).

const $ = (id) => document.getElementById(id);
const A_TOR = 2, B_TOR = 1;
const ERR_RANGE = [-16, -6];
const VIEW0 = { az: -0.95, el: 0.62 };
// Error colors: the legend gradient of the rrq page, with a lighter blue at the low end so that
// accurate points stay visible on the dark background.
const VIRIDIS = [[22, 48, 122], [5, 107, 170], [25, 199, 176], [242, 201, 61], [199, 31, 36]];
const DIVERGING = [[33, 102, 172], [146, 197, 222], [247, 247, 247], [244, 165, 130], [178, 24, 43]];

const state = {
  worker: null,
  started: 0,
  mesh: [4, 8],        // mesh drawn as wireframe (selected, or of the result)
  result: null,        // {m, mp, np, x: Float64Array(3m), u, uex, err, umax, stats}
  view: { ...VIEW0 },
  mode: 'error',
  clip: 1,
  screen: null,        // projected dots of the last draw, for picking
};

const sup = (e) => String(e).replace(/-/g, '⁻').replace(/\d/g, (d) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]);

function colormap(anchors, t) {
  const x = Math.min(Math.max(t, 0), 1) * (anchors.length - 1);
  const i = Math.min(Math.floor(x), anchors.length - 2), f = x - i;
  return anchors[i].map((a, k) => Math.round(a + f * (anchors[i + 1][k] - a)));
}

function colorOf(k) {
  const r = state.result;
  if (state.mode === 'error') {
    const v = Math.log10(Math.max(r.err[k], 1e-300));
    return colormap(VIRIDIS, (v - ERR_RANGE[0]) / (ERR_RANGE[1] - ERR_RANGE[0]));
  }
  return colormap(DIVERGING, 0.5 + 0.5 * r.u[k] / r.umax);
}

// ---------- controls and worker ----------

const radio = (name) => document.querySelector(`input[name="${name}"]:checked`).value;

function setStatus(text, mode = '') {
  $('status').className = `status ${mode}`;
  $('status-text').textContent = text;
}

function setRunning(running) {
  $('run').disabled = running;
  $('stop').disabled = !running;
  for (const input of document.querySelectorAll('input[name="mesh"]')) input.disabled = running;
}

function log(text) {
  const pre = $('log');
  pre.textContent += `${text}\n`;
  pre.scrollTop = pre.scrollHeight;
}

function run() {
  const [mp, np] = radio('mesh').split(',').map(Number);
  if (state.worker) state.worker.terminate();
  state.worker = new Worker('worker.js');
  state.worker.onmessage = onMessage;
  state.worker.onerror = (event) => fail(event.message || 'worker error');
  $('log').textContent = '';
  state.started = performance.now();
  setRunning(true);
  setStatus(`${mp}×${np}: starting`, 'running');
  state.worker.postMessage({ program: 'lap_field', args: [mp, np], collect: ['P ', 'G ', 'R '] });
}

function stop() {
  if (state.worker) state.worker.terminate();
  state.worker = null;
  setRunning(false);
  setStatus('Stopped.');
}

function fail(message) {
  stop();
  setStatus(message, 'error');
}

function onMessage({ data }) {
  if (data.type === 'line') {
    log(data.text);
    if (data.text.startsWith('# ')) setStatus(data.text.slice(2), 'running');
  } else if (data.type === 'done') {
    const seconds = (performance.now() - state.started) / 1000;
    try {
      parseResult(data.lines, seconds);
    } catch (error) {
      fail(`could not read the program output: ${error.message}`);
      return;
    }
    state.worker.terminate();
    state.worker = null;
    setRunning(false);
    setStatus(`Done in ${seconds.toFixed(1)} s.`);
    draw();
  } else if (data.type === 'error') {
    fail(data.message);
  }
}

function parseResult(lines, seconds) {
  const head = lines.find((l) => l.startsWith('G '));
  const tail = lines.find((l) => l.startsWith('R '));
  if (!head || !tail) throw new Error('missing G or R line');
  const [m, mp, np] = head.split(/\s+/).slice(1).map(Number);
  const r = {
    m, mp, np, x: new Float64Array(3 * m), u: new Float64Array(m), uex: new Float64Array(m),
    err: new Float64Array(m), umax: 0,
  };
  let k = 0;
  for (const line of lines) {
    if (!line.startsWith('P ')) continue;
    const f = line.trim().split(/\s+/);
    r.x[3 * k] = Number(f[1]); r.x[3 * k + 1] = Number(f[2]); r.x[3 * k + 2] = Number(f[3]);
    r.u[k] = Number(f[4]); r.uex[k] = Number(f[5]);
    r.err[k] = Math.abs(r.u[k] - r.uex[k]);
    r.umax = Math.max(r.umax, Math.abs(r.u[k]));
    k++;
  }
  if (k !== m) throw new Error(`expected ${m} points, read ${k}`);
  const t = tail.split(/\s+/).slice(1).map(Number);
  r.stats = { N: t[0], its: t[1], relres: t[2], points: t[3], maxErr: t[4],
              tNear: t[5], tSolve: t[6], tEval: t[7], seconds };
  state.result = r;
  state.mesh = [mp, np];
  renderStats();
}

// ---------- view ----------

function basis() {
  const { az, el } = state.view;
  return {
    ex: [-Math.sin(az), Math.cos(az), 0],
    ey: [-Math.sin(el) * Math.cos(az), -Math.sin(el) * Math.sin(az), Math.cos(el)],
    d: [Math.cos(el) * Math.cos(az), Math.cos(el) * Math.sin(az), Math.sin(el)],
  };
}

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const torus = (th, ph) => [(A_TOR + B_TOR * Math.cos(th)) * Math.cos(ph), (A_TOR + B_TOR * Math.cos(th)) * Math.sin(ph), B_TOR * Math.sin(th)];

function layout(canvas) {
  const W = canvas.clientWidth, H = canvas.clientHeight;
  return { W, H, s: Math.min(W / 7.0, H / 5.4), cx: W / 2, cy: H / 2 };
}

function draw() {
  const canvas = $('view');
  const dpr = window.devicePixelRatio || 1;
  const { W, H, s, cx, cy } = layout(canvas);
  if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
  }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, H);
  const { ex, ey, d } = basis();
  const P = (p) => [cx + s * dot(p, ex), cy - s * dot(p, ey)];
  const fg = getComputedStyle(document.body).color;

  // Items: panel edge segments and dots, drawn farthest first.
  const items = [];
  const [mp, np] = state.mesh;
  const addCurve = (f, n) => {
    let prev = f(0);
    for (let i = 1; i <= n; i++) {
      const cur = f(i / n);
      const mid = [(prev[0] + cur[0]) / 2, (prev[1] + cur[1]) / 2, (prev[2] + cur[2]) / 2];
      items.push({ depth: dot(mid, d), a: P(prev), b: P(cur) });
      prev = cur;
    }
  };
  // Panel edges: theta = 2 pi k / mp (toroidal circles), phi = 2 pi k / np (poloidal circles).
  for (let k = 0; k < mp; k++) addCurve((t) => torus(2 * Math.PI * k / mp, 2 * Math.PI * t), 144);
  for (let k = 0; k < np; k++) addCurve((t) => torus(2 * Math.PI * t, 2 * Math.PI * k / np), 72);

  const r = state.result;
  const radius = Math.max(2, 0.045 * s);
  state.screen = [];
  if (r) {
    for (let k = 0; k < r.m; k++) {
      const p = [r.x[3 * k], r.x[3 * k + 1], r.x[3 * k + 2]];
      if (p[2] > state.clip + 1e-9) continue;
      const q = P(p);
      const [cr, cg, cb] = colorOf(k);
      const item = { depth: dot(p, d), q, k, color: `rgb(${cr},${cg},${cb})` };
      items.push(item);
      state.screen.push(item);
    }
  }
  items.sort((u, v) => u.depth - v.depth);

  ctx.lineWidth = 1;
  ctx.strokeStyle = fg;
  for (const it of items) {
    if (it.a) {
      ctx.globalAlpha = Math.min(Math.max(0.1 + 0.45 * (it.depth + 3.2) / 6.4, 0.08), 0.55);
      ctx.beginPath(); ctx.moveTo(it.a[0], it.a[1]); ctx.lineTo(it.b[0], it.b[1]); ctx.stroke();
    } else {
      ctx.globalAlpha = 1;
      ctx.fillStyle = it.color;
      ctx.beginPath(); ctx.arc(it.q[0], it.q[1], radius, 0, 2 * Math.PI); ctx.fill();
    }
  }
  ctx.globalAlpha = 1;
  drawColorbar();
}

function drawColorbar() {
  const bar = $('colorbar');
  const ctx = bar.getContext('2d');
  const img = ctx.createImageData(256, 1);
  for (let i = 0; i < 256; i++) {
    const [r, g, b] = colormap(state.mode === 'error' ? VIRIDIS : DIVERGING, i / 255);
    img.data.set([r, g, b, 255], 4 * i);
  }
  ctx.putImageData(img, 0, 0);
  let ticks, title;
  if (state.mode === 'error') {
    ticks = [];
    for (let e = ERR_RANGE[0]; e <= ERR_RANGE[1]; e += 2) ticks.push(`10${sup(e)}`);
    title = '|u − u_exact|';
  } else {
    const m = state.result ? state.result.umax : 1;
    ticks = [-m, -m / 2, 0, m / 2, m].map((v) => (v === 0 ? '0' : v.toPrecision(2)));
    title = 'u';
  }
  $('ticks').innerHTML = ticks.map((t) => `<span>${t}</span>`).join('');
  $('colorbar-title').textContent = title;
}

function renderStats() {
  const r = state.result;
  const st = r.stats;
  const rows = [
    ['Mesh', `${r.mp}×${r.np}`],
    ['N', st.N.toLocaleString('en-US')],
    ['GMRES iterations', String(st.its)],
    ['Interior points', st.points.toLocaleString('en-US')],
    ['Max error', st.maxErr.toExponential(2)],
    ['Near/self weights', `${st.tNear.toFixed(1)} s`],
    ['GMRES', `${st.tSolve.toFixed(1)} s`],
    ['Evaluation', `${st.tEval.toFixed(1)} s`],
    ['Total', `${st.seconds.toFixed(1)} s`],
  ];
  $('stats').innerHTML = rows.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('');
}

// Frontmost drawn dot within 6 px of the pointer, or null.
function pick(clientX, clientY) {
  if (!state.screen || !state.screen.length) return null;
  const rect = $('view').getBoundingClientRect();
  const x = clientX - rect.left, y = clientY - rect.top;
  let best = null;
  for (const it of state.screen) {
    const dx = it.q[0] - x, dy = it.q[1] - y;
    if (dx * dx + dy * dy <= 36 && (!best || it.depth > best.depth)) best = it;
  }
  return best;
}

function setupInteraction() {
  const canvas = $('view');
  let drag = null;
  canvas.addEventListener('pointerdown', (e) => {
    drag = { x: e.clientX, y: e.clientY, view: { ...state.view } };
    canvas.setPointerCapture(e.pointerId);
    canvas.classList.add('dragging');
  });
  canvas.addEventListener('pointermove', (e) => {
    if (drag) {
      state.view.az = drag.view.az - (e.clientX - drag.x) * 0.008;
      state.view.el = Math.max(-1.5, Math.min(1.5, drag.view.el + (e.clientY - drag.y) * 0.008));
      draw();
      return;
    }
    const hit = pick(e.clientX, e.clientY);
    if (hit) {
      const r = state.result, k = hit.k;
      const c = [r.x[3 * k], r.x[3 * k + 1], r.x[3 * k + 2]].map((v) => v.toFixed(2)).join(', ');
      $('readout').textContent = `(${c}):  u = ${r.u[k].toFixed(10)},  |u − u_exact| = ${r.err[k].toExponential(1)}`;
    }
  });
  const end = (e) => {
    if (!drag) return;
    drag = null;
    canvas.classList.remove('dragging');
    if (canvas.hasPointerCapture(e.pointerId)) canvas.releasePointerCapture(e.pointerId);
  };
  canvas.addEventListener('pointerup', end);
  canvas.addEventListener('pointercancel', end);
  canvas.addEventListener('dblclick', () => { state.view = { ...VIEW0 }; draw(); });
  $('reset-view').addEventListener('click', () => { state.view = { ...VIEW0 }; draw(); });
  for (const input of document.querySelectorAll('input[name="color"]')) {
    input.addEventListener('change', () => { state.mode = radio('color'); draw(); });
  }
  for (const input of document.querySelectorAll('input[name="mesh"]')) {
    input.addEventListener('change', () => {
      if (!state.result) { state.mesh = radio('mesh').split(',').map(Number); draw(); }
    });
  }
  $('clip').addEventListener('input', () => {
    state.clip = Number($('clip').value);
    $('clip-value').textContent = state.clip.toFixed(1);
    draw();
  });
  new ResizeObserver(() => draw()).observe(canvas);
  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', draw);
}

$('run').addEventListener('click', run);
$('stop').addEventListener('click', stop);
setupInteraction();
draw();
