'use strict';
const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];
const el = (t, x, c) => { const n = document.createElement(t); if (x !== undefined) n.textContent = x; if (c) n.className = c; return n; };
const store = { get(k, d) { try { return JSON.parse(localStorage.getItem('nml.' + k)) ?? d; } catch { return d; } }, set(k, v) { try { localStorage.setItem('nml.' + k, JSON.stringify(v)); } catch { } } };
const toast = t => { const n = $('#toast'); n.textContent = t; n.classList.add('show'); clearTimeout(toast.t); toast.t = setTimeout(() => n.classList.remove('show'), 1800); };
/* ------------------------------------------------ Python back end: local server or in-browser interpreter */
let server = false, worker = null, seq = 0, waiting = new Map();
function startWorker() {
  worker = new Worker('worker.js', { type: 'module' });
  worker.onmessage = ({ data }) => {
    if (data.stage !== undefined) { if (data.stage) $('#sub').textContent = data.stage; return; }
    if (data.fatal) { $('#sub').textContent = 'Python could not start: ' + data.fatal; return; }
    waiting.get(data.id)?.(data.text); waiting.delete(data.id);
  };
  worker.onerror = e => { $('#sub').textContent = 'Python could not start. Update the browser and reload.'; };
}
async function api(name, payload = {}) {
  let text;
  if (server) text = await (await fetch('api/' + name, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(payload) })).text();
  else text = await new Promise(r => { const id = ++seq; waiting.set(id, r); worker.postMessage({ id, name, payload: JSON.stringify(payload) }); });
  const j = JSON.parse(text); if (j.error !== undefined) throw Error(j.error); return j.ok;
}
let busy = 0;
async function work(name, payload) { busy++; const t = setTimeout(() => { if (busy) $('#stop').hidden = server; }, 700); try { return await api(name, payload); } finally { busy--; clearTimeout(t); $('#stop').hidden = true; } }
$('#stop').onclick = () => { worker.terminate(); for (const r of waiting.values()) r('{"error":"Stopped"}'); waiting.clear(); startWorker(); };
/* ------------------------------------------------ navigation */
let tab = 'calc', index = null, routine = null, guided = null;
const fmt = () => ({ format: $('#fmt').value, digits: Number($('#dig').value) || 0 });
function show(t) { tab = t; $$('.tab').forEach(x => x.hidden = x.id !== 'tab-' + t); $$('nav button').forEach(b => b.classList.toggle('on', b.dataset.t === t)); heading(); scrollTo(0, 0); }
function heading() {
  const open = tab === 'lib' && !$('#page').hidden; $('#back').hidden = !open;
  $('#head').textContent = open ? (guided ? guided.title : routine.name) : 'Numerical Methods Library';
  if (index) $('#sub').textContent = open ? (guided ? 'Guided form' : routine.lib) : `${index.routines.length} routines · version ${index.version}`;
}
$$('nav button').forEach(b => b.onclick = () => { if (b.dataset.t === 'lib' && tab === 'lib') leave(); else show(b.dataset.t); });
function leave() { $('#page').hidden = true; $('#browse').hidden = false; heading(); }
$('#back').onclick = leave;
/* ------------------------------------------------ calculator */
let vars = store.get('vars', {}), hist = [], hpos = 0;
const cin = $('#calcIn');
const KEYS = ['sin', 'cos', 'tan', 'ln', 'log10', 'sqrt', 'asin', 'acos', 'atan', 'exp', '^', 'pi', '7', '8', '9', '/', '(', ')', '4', '5', '6', '*', 'x', ',', '1', '2', '3', '-', 'ans', '∫', '0', '.', 'E', '+', '⌫', 'C'];
for (const k of KEYS) { const b = el('button', k, /^[0-9.]$/.test(k) ? 'n' : /^[a-z]{2,}|∫/.test(k) ? 'f' : ''); b.type = 'button'; b.onpointerdown = e => e.preventDefault(); b.onclick = () => key(k); $('#keys').append(b); }
function insert(i, s, back = 0) { const a = i.selectionStart ?? i.value.length, z = i.selectionEnd ?? a; i.setRangeText(s, a, z, 'end'); if (back) i.setSelectionRange(a + s.length - back, a + s.length - back); i.dispatchEvent(new Event('input')); }
function key(k) {
  if (k === 'C') { cin.value = ''; cin.dispatchEvent(new Event('input')); } else if (k === '⌫') { const a = cin.selectionStart; if (a === cin.selectionEnd && a) cin.setSelectionRange(a - 1, a); insert(cin, ''); }
  else if (k === '∫') insert(cin, 'integral(, x, 0, 1)', 11); else if (/^(sin|cos|tan|ln|log10|sqrt|asin|acos|atan|exp)$/.test(k)) insert(cin, k + '()', 1); else insert(cin, k);
}
let pt; cin.oninput = () => { clearTimeout(pt); pt = setTimeout(() => preview(cin.value, $('#calcPreview')), 180); };
async function preview(s, box) { if (!s.trim()) { box.replaceChildren(); return true; } try { box.innerHTML = (await api('equation', { expression: s })).mathml; return true; } catch (e) { box.textContent = '…'; return false; } }
async function calc() {
  const s = cin.value.trim(); if (!s) return; $('#tapeHint')?.remove(); const it = el('div', undefined, 'item'); it.append(el('span', s)); $('#tape').append(it); hist.push(s); hpos = hist.length;
  it.onclick = () => { cin.value = s; cin.oninput(); };
  try { const r = await work('calc', { expression: s, vars, ...fmt() }); if (r.mathml) it.firstChild.innerHTML = r.mathml; it.append(el('span', '= ' + r.display, 'r')); vars.ans = r.value; if (r.name) vars[r.name] = r.value; store.set('vars', vars); cin.value = ''; cin.oninput(); }
  catch (e) { it.classList.add('err'); it.append(el('span', e.message, 'r')); }
  $('#tape').scrollTop = 1e9;
}
$('#calcGo').onclick = calc; cin.onkeydown = e => { if (e.key === 'Enter') calc(); if (e.key === 'ArrowUp' && hpos) { cin.value = hist[--hpos]; cin.oninput(); e.preventDefault(); } };
$$('.ex').forEach(b => b.onclick = () => { cin.value = b.textContent; cin.oninput(); });
$('#calcEq').onclick = () => equation(cin.value, {}, t => { cin.value = t; cin.oninput(); });
/* ------------------------------------------------ library menu (GAMS classes) */
const item = (id, name, purpose, tag, f) => { const b = el('button', undefined, 'rt'); b.type = 'button'; const n = el('b', name); b.append(n); if (tag) b.append(el('i', tag, 'tag')); b.append(el('span', purpose)); b.onclick = f; return b; };
function menu() {
  const m = $('#menu'), q = $('#search').value.trim().toLowerCase(), only = $('#onlyUser').checked, lib = $('#whichLib').value; m.replaceChildren();
  const rs = index.routines.filter(r => (!only || r[4]) && (!lib || r[5].startsWith(lib)));
  if (q) {
    const words = q.split(/\s+/), hit = rs.filter(r => words.every(w => (r[0] + ' ' + r[2] + ' ' + r[3].join(' ')).toLowerCase().includes(w))).sort((a, b) => (b[0] === q) - (a[0] === q) || b[0].startsWith(q) - a[0].startsWith(q) || a[0].localeCompare(b[0]));
    const gs = index.guided.filter(g => !lib && !g[4] && words.every(w => (g[2] + ' ' + g[3]).toLowerCase().includes(w)));
    for (const g of gs) m.append(item(g[0], g[2], g[3], 'quick', () => openGuided(g[0]))); for (const r of hit.slice(0, 150)) m.append(item(r[0], r[1], r[2], r[4] ? '' : 'auxiliary', () => openRoutine(r[0])));
    if (!hit.length && !gs.length) m.append(el('p', 'Nothing found. Try another word, or show the auxiliary routines.', 'hint')); else if (hit.length > 150) m.append(el('p', `Showing 150 of ${hit.length}. Refine the search.`, 'hint')); return;
  }
  if (!lib) { const d0 = el('details'), s0 = el('summary', 'Quick solvers '); s0.append(el('small', 'short forms for everyday problems')); d0.append(s0); for (const g of index.guided.filter(g => !g[4])) d0.append(item(g[0], g[2], g[3], '', () => openGuided(g[0]))); m.append(d0); }
  const top = new Map(); for (const r of rs) { const cs = r[3].length ? r[3] : ['~']; for (const c of cs) { const t = c[0]; if (!top.has(t)) top.set(t, new Map()); const g = top.get(t); if (!g.has(c)) g.set(c, []); g.get(c).push(r); } }
  for (const t of [...top.keys()].sort()) {
    const g = top.get(t), d = el('details'), s = el('summary', t === '~' ? 'Auxiliary routines ' : `${t}. ${index.classes[t] || 'Other'} `); s.append(el('small', '(' + new Set([...g.values()].flat().map(r => r[0])).size + ')')); d.append(s); m.append(d);
    d.ontoggle = () => {
      if (d.dataset.full || !d.open) return; d.dataset.full = 1;
      for (const c of [...g.keys()].sort()) { if (c === '~') { for (const r of g.get(c)) d.append(item(r[0], r[1], r[2], '', () => openRoutine(r[0]))); continue; } const x = el('details'), y = el('summary', `${c}. ${pathName(c)} `); y.append(el('small', '(' + g.get(c).length + ')')); x.append(y); for (const r of g.get(c)) x.append(item(r[0], r[1], r[2], r[4] ? '' : 'auxiliary', () => openRoutine(r[0]))); d.append(x); }
    };
  }
}
function pathName(c) { const p = []; for (let i = 2; i <= c.length; i++) { const k = c.slice(0, i); if (index.classes[k] && !/\d$/.test(c.slice(0, i) + '') | 1 && index.classes[k]) p.push(index.classes[k]); } return p.slice(-2).join(' › ') || index.classes[c[0]] || ''; }
$('#search').oninput = () => { clearTimeout(menu.t); menu.t = setTimeout(menu, 130); }; $('#onlyUser').onchange = $('#whichLib').onchange = menu;
/* ------------------------------------------------ routine page */
async function openRoutine(id, values) {
  routine = await api('routine', { id }); guided = null; pageHead(routine.purpose, routine.cat.map(c => c.join(' ')).join(' · ') || 'Auxiliary routine'); $('#bExample').hidden = !routine.example; $('#bDocs').hidden = false; $('#bForm').hidden = !routine.guided; $('#bForm').textContent = 'Guided form';
  build(values || {});
}
async function openGuided(id) { const g = await api('guided', { id }); guided = g; if (g.full) routine = await api('routine', { id }); pageHead(g.description, g.category); $('#bExample').hidden = false; $('#bDocs').hidden = !g.full; $('#bForm').hidden = !g.full; $('#bForm').textContent = 'Complete form'; build({}); }
function pageHead(p, c) { show('lib'); $('#browse').hidden = true; $('#page').hidden = false; $('#rPurpose').textContent = p; $('#rCat').textContent = c; $('#results').replaceChildren(); heading(); }
$('#bForm').onclick = () => guided ? openRoutine(guided.id) : openGuided(routine.id);
$('#bClear').onclick = () => { build({}, true); $('#results').replaceChildren(); };
$('#bExample').onclick = () => { if (guided) build({}); else { const v = {}; routine.args.forEach(a => { if (a.example !== null && a.example !== undefined) v[a.n] = a.example; }); build(v); } $('#results').replaceChildren(); toast('Example loaded'); };
const TYPES = { I: 'integer', R: 'real', D: 'real', C: 'complex', L: 'true / false', S: 'text' };
function build(v, empty) {
  const F = $('#fields'); F.replaceChildren(); let row = null; const extra = [];
  const small = b => { if (!row) { row = el('div', undefined, 'pair'); F.append(row); } row.append(b); };
  if (guided) { for (const f of guided.fields) { if (f.kind === 'number') small(numField(f.key, f.label, '', empty ? '' : String(f.default), 'D')); else { row = null; if (f.kind === 'table') F.append(tableField(f.key, f.label, '', empty ? '' : f.default.map(r => r.join('\t')).join('\n'), { heads: f.columns })); else F.append(codeField(f.key, f.label, '', empty ? '' : f.default, {})); } } return; }
  for (const a of routine.args) {
    const val = v[a.n];
    if (a.k === 's') { if (a.i === 'o') continue; const dim = TYPES[a.t]; if (a.i === 'io' && val === undefined && a.t !== 'I' && Object.keys(v).length) { extra.push(numField(a.n, a.n, dim, '', a.t)); continue; } small(numField(a.n, a.n, a.choices ? '' : dim, val ?? (empty && !a.choices ? '' : a.default), a.t, a.choices)); }
    else if (a.k === 'f') { row = null; F.append(codeField(a.n, a.call || a.n, a.sig ? '' : ' not used by this call', val ?? '', a)); }
    else { if (a.i === 'o') continue; const gsl = routine.lib.startsWith('GSL'), dims = a.d.map(d => (d[0] === '1' ? '' : d[0] + ':') + d[1]).join(' × '), t = tableField(a.n, a.n, `${TYPES[a.t]} · ${a.d.length > 1 ? 'matrix' : 'vector'}${gsl ? (a.opt ? ' · optional' : '') : ` (${dims})`}`, val ?? '', { matrix: a.d.length > 1, cplx: a.t === 'C' || a.cx }); if (a.i === 'io' && val === undefined) extra.push(t); else { row = null; F.append(t); } }
  }
  if (!routine.args.some(a => a.i !== 'o')) F.append(el('p', 'This routine has no input.', 'hint'));
  if (extra.length) { const d = el('details'), s = el('summary', 'Values that the routine fills or changes '); s.append(el('small', 'optional, zeros when empty')); d.append(s); const w = el('div'); w.style.padding = '0 8px'; w.append(...extra); d.append(w); F.append(d); }
}
function box(name, label, info) { const b = el('div', undefined, 'field'); b.dataset.n = name; const l = el('label', label + ' '); if (info) l.append(el('small', info)); b.append(l); return b; }
function numField(n, label, info, val, t, choices) {
  const b = box(n, label, info), i = t === 'L' || choices ? el('select') : el('input'); i.id = 'f-' + n; b.firstChild.htmlFor = i.id;
  if (t === 'L' || choices) for (const o of choices || ['true', 'false']) i.append(new Option(o)); else { i.autocomplete = 'off'; i.autocapitalize = 'off'; if (t !== 'S') { i.inputMode = t === 'I' ? 'numeric' : 'decimal'; i.dataset.num = t; } }
  i.value = String(val); b.append(i); b.read = () => i.value; return b;
}
function codeField(n, label, info, val, a) {
  const b = box(n, label, info), t = el('textarea'), p = el('div', undefined, 'preview'); t.id = 'f-' + n; b.firstChild.htmlFor = t.id; t.rows = Math.min(9, Math.max(1, val.split('\n').length)); t.value = val; t.autocapitalize = 'off'; t.spellcheck = false;
  if (a.help) b.append(el('p', a.help, 'hint')); const ln = el('div', undefined, 'line'), e = el('button', '√x', 'soft'); e.type = 'button'; e.title = 'Equation editor'; ln.append(t, e); b.append(ln, p); let k;
  t.oninput = () => { t.rows = Math.min(12, Math.max(1, t.value.split('\n').length)); clearTimeout(k); k = setTimeout(() => t.value.trim().startsWith('@') ? p.replaceChildren(el('span', 'Built-in sample function')) : preview(t.value, p), 200); }; t.oninput();
  e.onclick = () => { const s = t.value, c = t.selectionStart ?? s.length, x = s.lastIndexOf('\n', c - 1) + 1; let y = s.indexOf('\n', c); if (y < 0) y = s.length; const cur = s.slice(x, y), ind = cur.match(/^\s*/)[0]; equation(cur.trim().startsWith('@') ? '' : cur.trim(), a, r => { t.value = s.slice(0, x) + ind + r + s.slice(y); t.oninput(); }); };
  b.read = () => t.value; return b;
}
const cells = s => String(s).replace(/\r/g, '').split('\n').filter(r => r.trim() !== '').map(r => r.includes('\t') ? r.split('\t').map(c => c.trim()) : r.trim().split(/\s*;\s*|\s*,\s*|\s+/));
function tableField(n, label, info, val, o) {
  const b = box(n, label, info), w = el('div', undefined, 'scroll'), bar = el('div', undefined, 'mini'); let d = cells(val), text = null; const heads = o.heads; const blank = () => heads ? [heads.map(() => '')] : o.matrix ? [['', ''], ['', '']] : [[''], [''], ['']]; if (!d.length) d = blank();
  const wd = () => Math.max(...d.map(r => r.length));
  const grab = () => { if (text) d = cells(text.value); else d = [...w.querySelectorAll('tbody tr')].map(r => [...r.querySelectorAll('input')].map(i => i.value)); if (!d.length) d = blank(); };
  function draw() {
    w.replaceChildren(); text = null; if (d.length * wd() > 400) { asText(); return; }
    const c = wd(), t = el('table', undefined, 'tb'), h = el('tr'); h.append(el('th', '')); for (let j = 0; j < c; j++) h.append(el('th', heads?.[j] || String(j + 1))); const th = el('thead'); th.append(h); t.append(th); const tb = el('tbody');
    d.forEach((r, i) => { const tr = el('tr'); tr.append(el('td', String(i + 1), 'h')); for (let j = 0; j < c; j++) { const td = el('td'), q = el('input'); q.value = r[j] ?? ''; q.inputMode = 'decimal'; q.dataset.num = o.cplx ? 'C' : 'D'; q.autocomplete = 'off'; q.setAttribute('aria-label', `${n} row ${i + 1} column ${j + 1}`);
      q.onpaste = e => { const s = e.clipboardData.getData('text'); if (!/[\n\t;]|\S\s+\S/.test(s.trim())) return; e.preventDefault(); grab(); cells(s).forEach((pr, a) => pr.forEach((v, z) => { while (d.length <= i + a) d.push([]); while (d[i + a].length <= j + z) d[i + a].push(''); d[i + a][j + z] = v; })); draw(); toast('Pasted'); };
      q.onkeydown = e => { if (e.key === 'Enter') { e.preventDefault(); if (i === d.length - 1) { grab(); d.push(Array(c).fill('')); draw(); } w.querySelectorAll('tbody tr')[i + 1]?.querySelectorAll('input')[j]?.focus(); } }; td.append(q); tr.append(td); } tb.append(tr); }); t.append(tb); w.append(t);
  }
  function asText() { text = el('textarea'); text.rows = 8; text.value = d.map(r => r.join('\t')).join('\n'); w.replaceChildren(text); }
  const act = (t, f) => { const x = el('button', t); x.type = 'button'; x.onclick = f; bar.append(x); };
  act('+ Row', () => { grab(); d.push(Array(wd()).fill('')); draw(); }); act('− Row', () => { grab(); if (d.length > 1) d.pop(); draw(); });
  act('+ Col', () => { grab(); d.forEach(r => r.push('')); draw(); }); act('− Col', () => { grab(); if (wd() > 1) d.forEach(r => r.pop()); draw(); });
  act('Paste', async () => { try { const s = await navigator.clipboard.readText(); if (s.trim()) { d = cells(s); draw(); toast('Pasted'); } } catch { grab(); asText(); text.focus(); toast('Paste into the box with Ctrl+V'); } }); act('Copy', () => { grab(); copy(d.map(r => r.join('\t')).join('\n')); }); act('Text', () => { grab(); if (text) { draw(); } else asText(); });
  draw(); b.append(w, bar); b.read = () => { grab(); while (d.length && d[d.length - 1].every(c => c === '')) d.pop(); const r = d.map(x => x.map(c => c === '' ? '0' : c)); if (!d.length) d = blank(); return r; }; return b;
}
async function copy(t) { try { await navigator.clipboard.writeText(t); toast('Copied'); } catch { const a = el('textarea'); a.value = t; document.body.append(a); a.select(); document.execCommand('copy'); a.remove(); toast('Copied'); } }
$('#form').onsubmit = async e => {
  e.preventDefault(); document.activeElement?.blur(); const v = {}; for (const b of $('#fields').querySelectorAll('.field')) v[b.dataset.n] = b.read(); const R = $('#results'); R.replaceChildren(el('p', 'Calculating…', 'hint')); $('#bRun').disabled = true;
  try {
    let r; if (guided) { const p = {}; for (const f of guided.fields) p[f.key] = f.kind === 'number' ? num(v[f.key], f.label) : f.kind === 'table' ? v[f.key].map(q => q.map(c => f.complex ? c : num(c, f.label))) : v[f.key]; r = await work('guided_run', { id: guided.id, params: p, ...fmt() }); }
    else r = await work('run', { id: routine.id, values: v, ...fmt() });
    results(r);
  } catch (x) { R.replaceChildren(el('p', x.message, 'err')); } finally { $('#bRun').disabled = false; R.scrollIntoView({ block: 'start', behavior: 'smooth' }); }
};
function num(s, l) { const x = Number(s); if (String(s).trim() === '' || !Number.isFinite(x)) throw Error(l + ': enter a number'); return x; }
let last = null;
function results(r) {
  last = r; const R = $('#results'); R.replaceChildren(el('h2', 'Results')); const sel = $('#fmt').cloneNode(true); sel.removeAttribute('id'); sel.value = $('#fmt').value; sel.setAttribute('aria-label', 'Number format'); sel.onchange = async () => { $('#fmt').value = sel.value; saveFmt(); const n = await api('reformat', { outputs: last.outputs, ...fmt() }); results({ ...last, outputs: n.outputs }); }; R.append(sel);
  const s = r.outputs.filter(o => o.k === 's'), c = el('div', undefined, 'res'); for (const o of s) { const k = el('div', undefined, 'kv'); k.append(el('span', o.role ? o.role + ' ' + o.n : o.n), el('b', o.d === '' ? '—' : o.d)); c.append(k); } if (s.length) R.append(c);
  if (r.plot) { const h = el('div'); R.append(h); plot(h, r.plot); }
  for (const o of r.outputs.filter(o => o.k !== 's')) {
    const b = el('div', undefined, 'field'), l = el('div', o.n + ' ', 'lab'); l.append(el('small', `${o.v.length} × ${o.v[0]?.length ?? 0}`)); b.append(l); const w = el('div', undefined, 'scroll'), t = el('table', undefined, 'tb out'); if (o.k === 'm') { const h = el('tr'); h.append(el('th', '')); (o.columns || o.v[0].map((_, j) => j + 1)).forEach(x => h.append(el('th', String(x)))); t.append(h); }
    o.d.slice(0, 400).forEach((q, i) => { const tr = el('tr'); tr.append(el('td', String(i + 1), 'h')); q.forEach(x => tr.append(el('td', x))); t.append(tr); }); w.append(t); b.append(w); const m = el('div', undefined, 'mini'), act = (t, f) => { const x = el('button', t); x.type = 'button'; x.onclick = f; m.append(x); }; const raw = s => o.v.map(q => q.map(x => Array.isArray(x) ? `${x[0]}${x[1] < 0 || Object.is(x[1], -0) ? '-' : '+'}${Math.abs(x[1])}i` : x).join(s)).join('\n');
    act('Copy', () => copy(raw('\t'))); act('CSV', () => save(raw(','), o.n + '.csv')); const g = el('div');
    if (o.t !== 'C' && o.t !== 'S' && o.v.length > 1) act('Plot', () => { const cs = o.k === 'a' ? [{ label: o.n, x: o.v.map((_, i) => i + 1), y: o.v.map(q => q[0]) }] : null; if (cs) plot(g, { type: '2d', curves: cs }); else if (o.columns && o.v[0].length > 1) plot(g, { type: '2d', curves: o.columns.slice(1, 7).map((c, j) => ({ label: c, x: o.v.map(q => q[0]), y: o.v.map(q => q[j + 1]) })) }); else if (o.v[0].length > 1) plot(g, { type: '3d', x: o.v[0].map((_, j) => j + 1), y: o.v.map((_, i) => i + 1), z: o.v, label: o.n }); });
    b.append(m, g); R.append(b);
  }
  if (r.messages.length) R.append(el('h2', 'Messages from the routine'), el('div', r.messages.join('\n'), 'msg')); if (r.outputs.length === 0 && !r.messages.length) R.append(el('p', 'The routine finished. It returns no values.', 'hint'));
}
function save(t, n) { const a = el('a'); a.href = URL.createObjectURL(new Blob([t], { type: 'text/csv' })); a.download = n; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 5000); }
/* ------------------------------------------------ documentation */
$('#bDocs').onclick = () => docs(routine.id); $('#docX').onclick = () => $('#doc').close();
async function docs(id) {
  const d = await api('docs', { id }), B = $('#docB'); $('#docT').textContent = d.title || id.toUpperCase(); B.replaceChildren(el('p', d.signature)); const t = el('table'), h = el('tr'); ['Argument', 'Role', 'Type', 'Size'].forEach(x => h.append(el('th', x))); t.append(h); d.table.forEach(r => { const tr = el('tr'); r.forEach(x => tr.append(el('td', x))); t.append(tr); }); if (d.table.length) B.append(t);
  if (d.doc) B.append(el('h2', 'Description'), el('pre', d.doc)); for (const [k, l] of [['type', 'Precision variants'], ['keywords', 'Keywords'], ['author', 'Authors'], ['refs', 'References']]) if (d[k]) B.append(el('h2', l), el('p', d[k]));
  if (d.calls?.length) { B.append(el('h2', 'Routines called')); for (const c of d.calls) { const a = el('a', c.toUpperCase(), 'lk'); a.tabIndex = 0; a.onclick = () => docs(c); B.append(a); } } if (!$('#doc').open) $('#doc').showModal(); $('#doc').scrollTop = 0;
}
/* ------------------------------------------------ equation editor */
const TPL = [['a⁄b', '\\frac{#@}{#?}'], ['xⁿ', '#@^{#?}'], ['x₁', '#@_{#?}'], ['√', '\\sqrt{#0}'], ['ⁿ√', '\\sqrt[#?]{#0}'], ['( )', '\\left(#0\\right)'], ['|x|', '\\left|#0\\right|'], ['∫', '\\int_{#?}^{#?}#?\\,\\mathrm{d}x'], ['∑', '\\sum_{k=#?}^{#?}#?'], ['∏', '\\prod_{k=#?}^{#?}#?'], ['sin', '\\sin\\left(#0\\right)'], ['cos', '\\cos\\left(#0\\right)'], ['tan', '\\tan\\left(#0\\right)'], ['ln', '\\ln\\left(#0\\right)'], ['eˣ', 'e^{#0}'], ['Γ', '\\Gamma\\left(#0\\right)'], ['π', '\\pi'], ['∞', '\\infty'], ['·', '\\cdot'], ['=', '='], ['⌨', null]];
let mlReady = null, eqDone = null, eqCtx = {};
const loadML = () => mlReady ??= new Promise((r, j) => { const s = el('script'); s.src = 'vendor/mathlive.min.js'; s.onload = async () => { MathfieldElement.fontsDirectory = new URL('vendor/fonts', location.href).href; MathfieldElement.soundsDirectory = null; await customElements.whenDefined('math-field'); r(); }; s.onerror = () => { mlReady = null; j(Error('The equation editor could not be loaded')); }; document.head.append(s); });
for (const [l, t] of TPL) { const b = el('button', l); b.type = 'button'; b.onpointerdown = e => e.preventDefault(); b.onclick = () => { const m = $('#mf'); if (t === null) { mathVirtualKeyboard.visible ? mathVirtualKeyboard.hide() : mathVirtualKeyboard.show(); } else { m.insert(t, { focus: true, selectionMode: 'placeholder' }); m.dispatchEvent(new Event('input')); } m.focus(); }; $('#eqKeys').append(b); }
async function equation(text, ctx, done) {
  try { await loadML(); let tex = ''; let warn = ''; if (text.trim()) try { tex = (await api('to_latex', { expression: text })).latex; } catch (e) { warn = e.message + ' A new equation will replace it.'; } eqDone = done; eqCtx = { names: ctx.names || [], arrays: ctx.arrays || [] };
    $('#eqHint').textContent = warn || (ctx.names?.length ? 'Names available: ' + ctx.names.join(', ') + (ctx.arrays?.length ? '. Use the x₁ template for the elements of ' + ctx.arrays.join(', ') + '.' : '') : 'Build the equation with the templates or type it.'); $('#eq').showModal(); const m = $('#mf'); m.value = tex; m.smartMode = false; m.focus(); conv();
  } catch (e) { toast(e.message); }
}
let ct, cur = ''; function conv() { clearTimeout(ct); ct = setTimeout(async () => { const v = $('#mf').value; if (!v) { cur = ''; $('#eqOut').textContent = ''; return; } try { cur = (await api('from_latex', { latex: v, ...eqCtx })).expression; $('#eqOut').textContent = cur; $('#eqOk').disabled = false; } catch (e) { cur = ''; $('#eqOut').textContent = e.message; $('#eqOk').disabled = true; } }, 120); }
$('#mf').addEventListener('input', conv); $('#eqCancel').onclick = () => $('#eq').close(); $('#eqOk').onclick = () => { $('#eq').close(); if (cur) eqDone(cur); }; $('#eq').addEventListener('close', () => { try { mathVirtualKeyboard.hide(); } catch { } });
/* ------------------------------------------------ plots */
let mode = 2; const PF = { 2: 'sin(x)/x\ncos(x)*exp(-x^2/20)', 3: 'sin(sqrt(x^2 + y^2))/sqrt(x^2 + y^2)' }, PR = { 2: { a: ['x from', -12], b: ['x to', 12], n: ['points', 400] }, 3: { a: ['x from', -10], b: ['x to', 10], c: ['y from', -10], d: ['y to', 10], n: ['mesh', 45] } };
function plotForm() { $$('.seg button').forEach(b => b.classList.toggle('on', +b.dataset.m === mode)); $('#plotL').textContent = mode === 2 ? 'Functions of x, one per line. A curve (x(t), y(t)) is also accepted.' : 'z = f(x, y)'; $('#plotF').value = PF[mode]; const g = $('#plotR'); g.replaceChildren(); for (const [k, [l, v]] of Object.entries(PR[mode])) { const w = el('label', l), i = el('input'); i.value = v; i.inputMode = 'decimal'; i.dataset.num = 'D'; i.dataset.k = k; i.onchange = () => PR[mode][k][1] = i.value; w.append(i); g.append(w); } }
$$('.seg button').forEach(b => b.onclick = () => { PF[mode] = $('#plotF').value; mode = +b.dataset.m; plotForm(); draw(); });
async function draw() { PF[mode] = $('#plotF').value; $('#plotMsg').textContent = ''; const p = { expression: PF[mode] }; $$('#plotR input').forEach(i => p[i.dataset.k] = i.value); try { const d = await work('plot' + mode, p); plot($('#plotBox'), d, mode === 2 ? async (a, b) => (await api('plot2', { ...p, a, b })) : null); } catch (e) { $('#plotMsg').textContent = e.message; } }
$('#plotGo').onclick = draw; $('#plotEq').onclick = () => { const t = $('#plotF'), ls = t.value.split('\n'), i = mode === 2 ? t.value.slice(0, t.selectionStart).split('\n').length - 1 : 0; equation(ls[i] || '', {}, r => { ls[i] = r; t.value = ls.join('\n'); }); };
const COL = ['#007a80', '#c2500a', '#5a4fcf', '#a8336f', '#4d7c0f', '#8a5a00'];
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
function nice(a, b, n) { const r = (b - a) / n || 1, m = 10 ** Math.floor(Math.log10(r)), f = r / m, s = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * m, o = []; for (let v = Math.ceil(a / s) * s; v <= b + s * 1e-9; v += s) o.push(Math.abs(v) < s * 1e-9 ? 0 : v); return o; }
const lab = v => { const a = Math.abs(v); return a && (a >= 1e5 || a < 1e-3) ? v.toExponential(1).replace('e+', 'e') : String(+v.toPrecision(5)); };
function plot(host, data, more) {
  host.replaceChildren(); const c = el('canvas'); c.setAttribute('role', 'img'); c.setAttribute('aria-label', data.type === '2d' ? 'Graph of ' + data.curves.map(q => q.label).join(', ') : 'Surface ' + data.label); host.append(c); const W = Math.max(280, host.clientWidth || 600), H = Math.round(Math.min(W * .78, 520)), k = Math.min(devicePixelRatio || 1, 3); c.width = W * k; c.height = H * k; c.style.height = H + 'px'; const g = c.getContext('2d'); g.scale(k, k);
  const fin = a => a.filter(v => v !== null && Number.isFinite(+v)).map(Number), P = new Map(); let D = data, view, paint;
  if (data.type === '2d') {
    const L = 54, T = 12, B = 34, Rr = 12; const fit = () => { const x = fin(D.curves.flatMap(q => q.x)), y = fin(D.curves.flatMap(q => q.y)).sort((a, b) => a - b); let lo = y[0], hi = y[y.length - 1]; const p = y[Math.floor(y.length * .02)], q = y[Math.ceil(y.length * .98) - 1]; if (hi - lo > 30 * (q - p) && q > p) { lo = p - (q - p) * .3; hi = q + (q - p) * .3; } if (hi === lo) { hi += 1; lo -= 1; } const m = (hi - lo) * .06; view = [Math.min(...x), Math.max(...x), lo - m, hi + m]; if (view[0] === view[1]) view[1]++; }; fit(); let cross = null;
    paint = () => {
      const [a, b, u, v] = view, X = x => L + (x - a) / (b - a) * (W - L - Rr), Y = y => H - B - (y - u) / (v - u) * (H - T - B); g.clearRect(0, 0, W, H); g.font = '12px system-ui'; g.lineWidth = 1; g.fillStyle = css('--mut');
      g.textAlign = 'center'; for (const x of nice(a, b, W / 80)) { g.strokeStyle = x === 0 ? css('--mut') : css('--line'); g.beginPath(); g.moveTo(X(x), T); g.lineTo(X(x), H - B); g.stroke(); g.fillText(lab(x), X(x), H - B + 16); } g.textAlign = 'right'; for (const y of nice(u, v, H / 55)) { g.strokeStyle = y === 0 ? css('--mut') : css('--line'); g.beginPath(); g.moveTo(L, Y(y)); g.lineTo(W - Rr, Y(y)); g.stroke(); g.fillText(lab(y), L - 6, Y(y) + 4); }
      g.save(); g.beginPath(); g.rect(L, T, W - L - Rr, H - T - B); g.clip(); D.curves.forEach((q, i) => { g.strokeStyle = COL[i % COL.length]; g.lineWidth = 2.2; g.beginPath(); let pen = false, py; q.y.forEach((y, j) => { if (y === null || q.x[j] === null) { pen = false; return; } const Yy = Math.max(-1e4, Math.min(1e4, Y(y))); if (pen && Math.abs(Yy - py) > 3 * H) pen = false; pen ? g.lineTo(X(q.x[j]), Yy) : g.moveTo(X(q.x[j]), Yy); pen = true; py = Yy; }); g.stroke(); });
      if (cross !== null) { const x = a + (cross - L) / (W - L - Rr) * (b - a); g.strokeStyle = css('--mut'); g.lineWidth = 1; g.beginPath(); g.moveTo(cross, T); g.lineTo(cross, H - B); g.stroke(); D.curves.forEach((q, i) => { let n = 0, bd = 1e300; q.x.forEach((t, j) => { if (t !== null && q.y[j] !== null && Math.abs(t - x) < bd) { bd = Math.abs(t - x); n = j; } }); g.fillStyle = COL[i % COL.length]; g.beginPath(); g.arc(X(q.x[n]), Y(q.y[n]), 4, 0, 7); g.fill(); g.textAlign = cross > W / 2 ? 'right' : 'left'; g.fillText(`${lab(q.x[n])}, ${lab(q.y[n])}`, cross + (cross > W / 2 ? -8 : 8), T + 14 + 15 * i); }); } g.restore();
    }; const leg = el('div', undefined, 'hint'); data.curves.forEach((q, i) => { const s = el('span', '━ ' + q.label + '  '); s.style.color = COL[i % COL.length]; leg.append(s); }); host.append(leg, el('p', 'Drag to move, pinch or scroll to zoom, tap to read values, double tap to reset.', 'hint'));
    let rt; const redo = () => { paint(); if (more) { clearTimeout(rt); rt = setTimeout(async () => { try { const d = await more(view[0], view[1]); D = d; paint(); } catch { } }, 250); } }; const zoom = (f, cx, cy) => { const [a, b, u, v] = view, x = a + (cx - L) / (W - L - Rr) * (b - a), y = u + (H - B - cy) / (H - T - B) * (v - u); view = [x + (a - x) * f, x + (b - x) * f, y + (u - y) * f, y + (v - y) * f]; redo(); };
    gest(c, (dx, dy) => { cross = null; const [a, b, u, v] = view, x = dx / (W - L - Rr) * (b - a), y = dy / (H - T - B) * (v - u); view = [a - x, b - x, u + y, v + y]; redo(); }, zoom, x => { cross = x; paint(); }, () => { D = data; cross = null; fit(); paint(); });
  } else {
    let A = .7, E = .5, S = 1; const nx = D.x.length, ny = D.y.length, z = fin(D.z.flat()), lo = Math.min(...z), hi = Math.max(...z), hue = t => { const s = [[19, 52, 110], [0, 122, 128], [120, 190, 90], [250, 205, 70]], f = Math.max(0, Math.min(2.999, t * 3)), i = Math.floor(f), r = f - i; return s[i].map((q, j) => q + (s[i + 1][j] - q) * r); };
    paint = () => {
      g.clearRect(0, 0, W, H); const ca = Math.cos(A), sa = Math.sin(A), ce = Math.cos(E), se = Math.sin(E), R = Math.min(W, H * 1.25) * .34 * S, pr = (x, y, w) => { const u = x * ca - y * sa, v = x * sa + y * ca; return [W / 2 + u * R, H / 2 + (v * se - w * ce) * R, v * ce + w * se]; }; const q = [], gx = i => 2 * i / (nx - 1) - 1, gy = j => 2 * j / (ny - 1) - 1, gz = t => 1.3 * ((t - lo) / (hi - lo || 1) - .5);
      const box = [[-1, -1], [1, -1], [1, 1], [-1, 1]]; g.strokeStyle = css('--line'); g.lineWidth = 1; g.beginPath(); box.forEach((p, i) => { const s = pr(p[0], p[1], -.65), e = pr(...box[(i + 1) % 4], -.65); g.moveTo(s[0], s[1]); g.lineTo(e[0], e[1]); }); g.stroke();
      const V = D.z.map((r, j) => r.map((t, i) => t === null || !Number.isFinite(+t) ? null : pr(gx(i), gy(j), gz(+t)))); for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) { const p = [V[j][i], V[j][i + 1], V[j + 1][i + 1], V[j + 1][i]]; if (p.some(s => !s)) continue; const t = (+D.z[j][i] + +D.z[j][i + 1] + +D.z[j + 1][i + 1] + +D.z[j + 1][i]) / 4, a = (+D.z[j][i + 1] - +D.z[j][i]) / (hi - lo || 1) * nx * .5, b = (+D.z[j + 1][i] - +D.z[j][i]) / (hi - lo || 1) * ny * .5; q.push([p[0][2] + p[1][2] + p[2][2] + p[3][2], p, (t - lo) / (hi - lo || 1), .72 + .28 / Math.sqrt(1 + a * a + b * b) + .12 * Math.tanh(b - a)]); }
      q.sort((a, b) => a[0] - b[0]); for (const [, p, t, s] of q) { const r = hue(t).map(v => Math.min(255, v * s) | 0); g.fillStyle = g.strokeStyle = `rgb(${r})`; g.beginPath(); p.forEach((v, i) => i ? g.lineTo(v[0], v[1]) : g.moveTo(v[0], v[1])); g.closePath(); g.fill(); if (nx * ny < 6000) g.strokeStyle = 'rgba(0,20,30,.22)'; g.lineWidth = .5; g.stroke(); }
      g.fillStyle = css('--ink'); g.font = '12px system-ui'; g.textAlign = 'center'; for (const [t, x, y] of [[`x ${lab(D.x[0])}`, -1, 1.16], [lab(D.x[nx - 1]), 1, 1.16], [`y ${lab(D.y[0])}`, 1.16, -1], [lab(D.y[ny - 1]), 1.16, 1]]) { const s = pr(x, y, -.65); g.fillText(t, s[0], s[1] + 4); } for (let i = 0; i < 80; i++) { g.fillStyle = `rgb(${hue(1 - i / 79).map(v => v | 0)})`; g.fillRect(W - 22, 20 + i * 1.3, 10, 1.6); } g.fillStyle = css('--ink'); g.textAlign = 'right'; g.fillText(lab(hi), W - 27, 27); g.fillText(lab(lo), W - 27, 124);
    }; host.append(el('p', 'z = ' + data.label + '. Drag to rotate, pinch or scroll to zoom, double tap to reset.', 'hint')); gest(c, (dx, dy) => { A += dx * .01; E = Math.max(-.1, Math.min(1.57, E + dy * .01)); paint(); }, f => { S = Math.max(.4, Math.min(5, S / f)); paint(); }, () => { }, () => { A = .7; E = .5; S = 1; paint(); });
  } paint();
}
function gest(c, drag, zoom, tap, reset) {
  const P = new Map(); let moved = 0, lt = 0, dist = 0; const pos = e => { const r = c.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  c.onpointerdown = e => { c.setPointerCapture(e.pointerId); P.set(e.pointerId, pos(e)); moved = 0; dist = 0; }; c.onpointermove = e => { if (!P.has(e.pointerId)) return; const o = P.get(e.pointerId), n = pos(e); P.set(e.pointerId, n); if (P.size === 1) { moved += Math.abs(n[0] - o[0]) + Math.abs(n[1] - o[1]); if (moved > 4) drag(n[0] - o[0], n[1] - o[1]); } else { const [a, b] = [...P.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]); if (dist) zoom(dist / d, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2); dist = d; moved = 99; } };
  c.onpointerup = c.onpointercancel = e => { const p = P.get(e.pointerId); P.delete(e.pointerId); dist = 0; if (moved < 5 && p) { if (e.timeStamp - lt < 320) { reset(); lt = 0; } else { tap(p[0]); lt = e.timeStamp; } } }; c.onwheel = e => { e.preventDefault(); const p = pos(e); zoom(e.deltaY > 0 ? 1.15 : .87, ...p); };
}
/* ------------------------------------------------ keypad for numbers: sign, exponent and imaginary unit are missing on phone keyboards */
let ni = null; document.addEventListener('focusin', e => { ni = e.target.dataset?.num ? e.target : null; $('#pad').hidden = !ni; if (ni) $('#pad [data-k=i]').hidden = ni.dataset.num !== 'C'; }); document.addEventListener('focusout', () => setTimeout(() => { if (!document.activeElement?.dataset?.num) $('#pad').hidden = true; }, 60));
$$('#pad button').forEach(b => { b.onpointerdown = e => e.preventDefault(); b.onclick = () => { if (!ni) return; const k = b.dataset.k; let v = ni.value; if (k === 'next') { const a = $$('#fields input,#fields select,#fields textarea,#plotR input').filter(x => x.offsetParent); a[(a.indexOf(ni) + 1) % a.length].focus(); return; } if (k === 'clear') v = ''; if (k === 'sign') v = v.startsWith('-') ? v.slice(1) : '-' + v; if (k === 'e') v = /e/i.test(v) ? v : (v || '1') + 'e'; if (k === 'nsign') v = /e/i.test(v) ? v.replace(/e([+-]?)/i, (_, s) => 'e' + (s === '-' ? '' : '-')) : (v || '1') + 'e-'; if (k === 'i') v += 'i'; ni.value = v; ni.dispatchEvent(new Event('change')); ni.focus(); }; });
/* ------------------------------------------------ settings and help */
function saveFmt() { store.set('fmt', fmt()); demo(); } async function demo() { try { const r = await api('calc', { expression: '12345.678901', ...fmt() }); $('#fmtDemo').textContent = 'Example: 12345.678901 is shown as ' + r.display; } catch { } }
$('#fmt').onchange = $('#dig').onchange = saveFmt; const F0 = store.get('fmt', null); if (F0) { $('#fmt').value = F0.format; $('#dig').value = F0.digits; }
const HELP = [['Calculator', 'Type or tap an expression and press =. Use ^ for powers, ans for the last result and name = value to keep a variable. integral(f, x, a, b), sum(f, k, a, b), prod(f, k, a, b), diff(f, x, x0) and solve(f, x, a, b) are available, as well as every library function that takes only numbers, such as dgamma(4.5).'], ['Library', 'Open a class or search by name or purpose. Load example fills every field with data that work. Change the values and press Calculate. Documentation shows the meaning of each argument.'], ['Functions', 'Write one expression, such as exp(-x^2), when the routine needs a value. When it needs several values, write one assignment per line, such as fvec[1] = x[1]^2 - x[2]. The √x button opens the equation editor for the current line. Conditions (value if x > 0 else 0) and loops (for i in range(1, n+1):) are accepted.'], ['Tables', 'Copy cells from a spreadsheet and paste them into the first cell with Ctrl+V or the Paste button. Results are copied in the same way. Complex numbers are written as 1.5-2i.'], ['Leading dimensions', 'LDA, NM and similar arguments are the number of rows of the table. INCX and INCY are the steps between elements and are usually 1.']];
for (const [t, x] of HELP) { const d = el('details'), p = el('p', x); p.style.padding = '0 12px'; d.append(el('summary', t), p); $('#help').append(d); }
/* ------------------------------------------------ start */
(async () => {
  try { const r = await fetch('api/ping'); server = r.ok && (await r.text()) === 'nml'; } catch { }
  if (!server) startWorker(); plotForm(); $('#sub').textContent = 'Starting Python…';
  if (!server && 'serviceWorker' in navigator && location.protocol === 'https:') navigator.serviceWorker.register('sw.js').catch(() => { });
  index = await api('index'); $('#about').textContent = `Version ${index.version}. ${index.routines.filter(r => r[5].startsWith('SLATEC')).length} routines converted from the SLATEC library and ${index.routines.filter(r => r[5].startsWith('GSL')).length} forms for the converted GNU Scientific Library 2.9. Licence: MIT for the program and the SLATEC part; GNU General Public License, version 3 or later, for the part converted from the GNU Scientific Library. No warranty. Source: github.com/paamjr1967/Numerical_Methods_Library. Python runs ${server ? 'on the local server' : 'inside this browser'}.`; heading(); menu(); demo(); draw(); window.nmlReady = true;
})();
