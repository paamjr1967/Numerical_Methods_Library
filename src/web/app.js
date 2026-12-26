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
/* numerical type of the real numbers: name, significant digits, radix, text */
const TYPES64 = 'binary64', NT = [['binary16', 3, 2, '3 digits, up to 6.6e4'], ['binary32', 7, 2, '7 digits, up to 3.4e38'], ['binary64', 16, 2, '16 digits, up to 1.8e308'], ['binary128', 34, 2, '34 digits, up to 1.2e4932'], ['binary256', 71, 2, '71 digits, up to 1.6e78913'], ['decimal32', 7, 10, '7 digits, up to 9.9e96'], ['decimal64', 16, 10, '16 digits, up to 9.9e384'], ['decimal128', 34, 10, '34 digits, up to 9.9e6144']];
const nt = () => $('#ntype').value || TYPES64;
for (const [l, x] of [['Binary', 2], ['Decimal', 10]]) { const g = el('optgroup'); g.label = l; for (const t of NT.filter(t => t[2] === x)) { const o = new Option(t[0], t[0]); g.append(o); } $('#ntype').append(g); }
$('#ntype').value = NT.some(t => t[0] === store.get('type', '')) ? store.get('type', '') : TYPES64;
function typeCards() { $('#typeList').replaceChildren(...NT.map(t => { const b = el('button', undefined, 'ty' + (t[0] === nt() ? ' on' : '')); b.type = 'button'; b.setAttribute('role', 'radio'); b.setAttribute('aria-checked', t[0] === nt()); b.append(el('b', t[0] + (t[0] === TYPES64 ? ' (default)' : '')), el('span', t[3])); b.onclick = () => { $('#ntype').value = t[0]; setType(); }; return b; })); }
function setType() { store.set('type', nt()); typeCards(); toast(`Real numbers: ${nt()}, ${NT.find(t => t[0] === nt())[1]} digits`); if (index) demo(); if (tab === 'plot') draw(); }
$('#ntype').onchange = setType; typeCards();
async function encoding() { const B = $('#encOut'); B.replaceChildren(el('p', 'Calculating…', 'hint')); try { const r = (await work('encode', { value: $('#encIn').value })).encodings; B.replaceChildren(); for (const e of r) { const d = el('div', undefined, 'enc'); d.append(el('b', e.name), el('code', e.hex.replace(/(.{8})(?=.)/g, '$1 ')), el('span', e.exact ? 'exact value ' + e.exact : e.value)); d.onclick = () => copy(e.hex); B.append(d); } } catch (e) { B.replaceChildren(el('p', e.message, 'err')); } }
$('#encGo').onclick = encoding; $('#encBox').ontoggle = () => { if ($('#encBox').open && !$('#encOut').firstChild) encoding(); };
const fmt = () => ({ format: $('#fmt').value, digits: Number($('#dig').value) || 0, type: nt() });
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
  try { const r = await work('calc', { expression: s, vars, ...fmt() }); if (r.mathml) it.firstChild.innerHTML = r.mathml; it.append(el('span', '= ' + r.display, 'r' + (r.display.length > 24 ? ' long' : ''))); if (nt() !== TYPES64) it.append(el('small', nt() + (r.digits ? `, about ${r.digits} digits are reliable` : ''), 'nt')); vars.ans = r.value; if (r.name) vars[r.name] = r.value; store.set('vars', vars); cin.value = ''; cin.oninput(); }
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
  const rec = store.get('recent', []).map(k => rs.find(r => r[0] === k)).filter(Boolean); if (rec.length) { const w = el('div', undefined, 'recent'); w.append(el('span', 'Recent')); for (const r of rec) { const b = el('button', r[1]); b.type = 'button'; b.title = r[2]; b.onclick = () => openRoutine(r[0]); w.append(b); } m.append(w); }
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
  routine = await api('routine', { id }); guided = null; pageHead(routine.purpose, routine.cat.map(c => c.join(' ')).join(' · ') || 'Auxiliary routine', routine.help); $('#bExample').hidden = !routine.example; $('#bDocs').hidden = false; $('#bForm').hidden = !routine.guided; $('#bForm').textContent = 'Guided form';
  store.set('recent', [routine.id, ...store.get('recent', []).filter(k => k !== routine.id)].slice(0, 8)); build(values || examples());
}
const examples = () => { const v = {}; routine.args.forEach(a => { if (a.example !== null && a.example !== undefined) v[a.n] = a.example; }); return v; };
async function openGuided(id) { const g = await api('guided', { id }); guided = g; if (g.full) routine = await api('routine', { id }); pageHead(g.description, g.category); $('#bExample').hidden = false; $('#bDocs').hidden = !g.full; $('#bForm').hidden = !g.full; $('#bForm').textContent = 'Complete form'; build({}); }
function pageHead(p, c, h) { $('#rHelp').textContent = h || ''; $('#rHelp').hidden = !h; show('lib'); $('#browse').hidden = true; $('#page').hidden = false; $('#rPurpose').textContent = p; $('#rCat').textContent = c; $('#results').replaceChildren(); heading(); }
$('#bForm').onclick = () => guided ? openRoutine(guided.id) : openGuided(routine.id);
$('#bClear').onclick = () => { build({}, true); $('#results').replaceChildren(); };
$('#bExample').onclick = () => { build(guided ? {} : examples()); $('#results').replaceChildren(); toast('Example loaded'); };
const TYPES = { I: 'integer', R: 'real', D: 'real', C: 'complex', L: 'true / false', S: 'text' };
function build(v, empty) {
  const F = $('#fields'); F.replaceChildren(); let row = null; const extra = [];
  const small = b => { if (!row) { row = el('div', undefined, 'pair'); F.append(row); } row.append(b); };
  if (guided) { for (const f of guided.fields) { if (f.kind === 'number') small(numField(f.key, f.label, '', empty ? '' : String(f.default), 'D')); else { row = null; if (f.kind === 'table') F.append(tableField(f.key, f.label, '', empty ? '' : f.default.map(r => r.join('\t')).join('\n'), { heads: f.columns })); else F.append(codeField(f.key, f.label, '', empty ? '' : f.default, {})); } } return; }
  const groups = routine.groups || [], done = new Set();
  for (const a of routine.args) {
    const val = v[a.n], label = a.label || a.n; if (done.has(a.n)) continue; const grp = groups.find(g => g.includes(a.n));
    if (grp) { row = null; grp.forEach(n => done.add(n)); F.append(groupField(grp.map(n => routine.args.find(x => x.n === n)), v)); }
    else if (a.k === 's') { if (a.i === 'o') continue; const dim = a.opt ? 'optional' : TYPES[a.t]; if (a.i === 'io' && val === undefined && a.t !== 'I' && Object.keys(v).length) { extra.push(numField(a.n, label, dim, '', a.t)); continue; }
      const f = numField(a.n, label, a.choices ? '' : dim, val ?? (empty && !a.choices ? '' : a.default), a.t, a.choices); if (f.wide) { row = null; F.append(f); } else small(f); }
    else if (a.k === 'f') { row = null; F.append(codeField(a.n, a.call || a.n, a.sig ? (a.opt ? 'optional' : '') : 'not used by this call', val ?? '', a)); }
    else { if (a.i === 'o') continue; const own = !routine.lib.startsWith('SLATEC'), dims = a.d.map(d => (d[0] === '1' ? '' : d[0] + ':') + d[1]).join(' × '), info = `${TYPES[a.t]} · ${a.d.length > 1 ? 'matrix' : 'list'}${own ? (a.opt ? ' · optional' : '') : ` (${dims})`}`, cplx = a.t === 'C' || a.cx, t = a.d.length > 1 ? tableField(a.n, label, info, val ?? '', { matrix: true, cplx }) : listField(a.n, label, info, val ?? '', { cplx }); if (a.i === 'io' && val === undefined) extra.push(t); else { row = null; F.append(t); } }
  }
  if (!routine.args.some(a => a.i !== 'o')) F.append(el('p', 'This routine has no input.', 'hint'));
  if (extra.length) { const d = el('details'), s = el('summary', 'Values that the routine fills or changes '); s.append(el('small', 'optional, zeros when empty')); d.append(s); const w = el('div'); w.style.padding = '0 8px'; w.append(...extra); d.append(w); F.append(d); }
}
function box(name, label, info) { const b = el('div', undefined, 'field'); b.dataset.n = name; const l = el('label', label + ' '); if (info) l.append(el('small', info)); b.append(l); return b; }
function numField(n, label, info, val, t, choices) {
  const b = box(n, label, info); if (t === 'L') choices = ['true', 'false'];
  if (choices && choices.length < 5 && choices.join('').length < 40) {
    let cur = choices.includes(String(val)) ? String(val) : choices[0]; const g = el('div', undefined, 'seg opts'); g.setAttribute('role', 'radiogroup'); g.setAttribute('aria-label', label); b.wide = choices.join('').length > 12;
    for (const o of choices) { const q = el('button', o); q.type = 'button'; q.setAttribute('role', 'radio'); q.onclick = () => { cur = o; mark(); }; g.append(q); } const mark = () => [...g.children].forEach(q => { const on = q.textContent === cur; q.classList.toggle('on', on); q.setAttribute('aria-checked', on); }); mark(); b.append(g); b.read = () => cur; return b;
  }
  const i = choices ? el('select') : el('input'); i.id = 'f-' + n; b.firstChild.htmlFor = i.id; b.wide = Boolean(choices) && Math.max(...choices.map(o => o.length)) > 14;
  if (choices) for (const o of choices) i.append(new Option(o)); else { i.autocomplete = 'off'; i.autocapitalize = 'off'; if (t !== 'S') { i.inputMode = t === 'I' ? 'numeric' : 'decimal'; i.dataset.num = t; } i.onfocus = () => setTimeout(() => i.select(), 0); }
  i.value = String(val); b.append(i); b.read = () => i.value; return b;
}
function codeField(n, label, info, val, a) {
  const b = box(n, '', info), list = el('div', undefined, 'eqs'), t = el('textarea'), bar = el('div', undefined, 'mini'), system = a.sig?.kind === 'S'; b.classList.add('fn'); t.id = 'f-' + n; b.firstChild.htmlFor = t.id; b.firstChild.prepend(el('i', label, 'fx'), system ? ' ' : ' = ');
  t.value = val; t.autocapitalize = 'off'; t.spellcheck = false; t.hidden = true; t.setAttribute('aria-label', label); if (a.help) b.append(el('p', a.help, 'hint')); b.append(list, t, bar); let k;
  const lines = () => t.value.split('\n'), put = l => { t.value = l.join('\n'); draw(); };
  const edit = i => { const l = lines(), s = l[i] ?? '', ind = s.match(/^\s*/)[0]; equation(s.trim().startsWith('@') ? '' : s.trim(), { ...a, label: system ? '' : label }, r => { l[i] = ind + r; put(l); }); };
  async function draw() {
    t.rows = Math.min(12, Math.max(2, lines().length)); if (!t.hidden) { preview(t.value, list); return; }
    const l = lines(), full = t.value.trim() !== '', sample = t.value.trim().startsWith('@'); let m = []; if (full && !sample) try { m = (await api('equations', { lines: l })).mathml; } catch { } if (l.join('\n') !== t.value || !t.hidden) return; list.replaceChildren();
    l.forEach((s, i) => { if (full && !s.trim()) return; const r = el('div', undefined, 'eqr'), q = el('button', undefined, 'eqn'); q.type = 'button'; q.setAttribute('aria-label', (s.trim() || 'Empty') + ', open in the equation editor'); if (!full) q.append(el('span', 'Tap to write the equation', 'hint')); else if (sample) q.append(el('span', 'Built-in sample function ' + s.trim())); else if (m[i]) q.innerHTML = m[i]; else q.append(el('code', s)); q.onclick = () => edit(i); r.append(q);
      if (l.length > 1) { const x = el('button', '×', 'del'); x.type = 'button'; x.setAttribute('aria-label', 'Delete line ' + (i + 1)); x.onclick = () => { l.splice(i, 1); put(l); }; r.append(x); } list.append(r); });
  }
  const act = (x, f) => { const q = el('button', x); q.type = 'button'; q.onclick = f; bar.append(q); return q; };
  act('√x Equation editor', () => { if (t.hidden) edit(Math.max(0, lines().findIndex(s => !s.trim()) < 0 ? 0 : lines().findIndex(s => !s.trim()))); else { const c = t.selectionStart ?? 0; edit(t.value.slice(0, c).split('\n').length - 1); } });
  if (a.sig) act(system ? '+ Equation' : '+ Line', () => { const l = t.value.trim() ? [...lines(), ''] : ['']; edit.n = l.length - 1; equation('', { ...a, label: '' }, r => { l[edit.n] = r; put(l); }); });
  const tx = act('Text', () => { t.hidden = !t.hidden; tx.classList.toggle('on', !t.hidden); draw(); if (!t.hidden) t.focus(); });
  t.oninput = () => { clearTimeout(k); k = setTimeout(draw, 200); }; draw(); b.read = () => t.value; return b;
}
/* list of numbers: a grid of cells that fits the width of the phone */
function listField(n, label, info, val, o) {
  const b = box(n, label, info), w = el('div', undefined, 'cells'), bar = el('div', undefined, 'mini'), fillBox = el('div'); let d = cells(val).flat(), text = null; const count = el('small', '', 'count'); b.firstChild.append(count); if (!d.length) d = ['', '', ''];
  const grab = () => { d = text ? cells(text.value).flat() : [...w.querySelectorAll('input')].map(i => i.value); if (!d.length) d = ['']; };
  const tell = () => { const k = (text ? cells(text.value).flat() : [...w.querySelectorAll('input')].map(i => i.value)).filter(x => x !== '').length; count.textContent = ` · ${k} value${k === 1 ? '' : 's'}`; };
  function draw(focus) {
    w.replaceChildren(); text = null; if (d.length > 300) { asText(); return; }
    d.forEach((x, i) => { const c = el('label'), q = el('input'); c.append(el('span', String(i + 1)), q); q.value = x; q.inputMode = 'decimal'; q.autocomplete = 'off'; q.dataset.num = o.cplx ? 'C' : 'D'; q.setAttribute('aria-label', `${label} ${i + 1}`); q.oninput = tell; q.onfocus = () => setTimeout(() => q.select(), 0);
      q.onpaste = e => { const s = e.clipboardData.getData('text'); if (!/[\n\t;,]|\S\s+\S/.test(s.trim())) return; e.preventDefault(); grab(); d.splice(i, d.length, ...d.slice(i).map((v, k) => cells(s).flat()[k] ?? v), ...cells(s).flat().slice(d.length - i)); draw(); toast('Pasted'); };
      q.onkeydown = e => { if (e.key === 'Enter') { e.preventDefault(); if (i === d.length - 1) { grab(); d.push(''); draw(i + 1); } else w.querySelectorAll('input')[i + 1].focus(); } }; w.append(c); }); if (focus !== undefined) w.querySelectorAll('input')[focus]?.focus(); tell();
  }
  function asText() { text = el('textarea'); text.rows = 5; text.value = d.filter(x => x !== '').join('\n'); text.oninput = tell; text.setAttribute('aria-label', label); w.replaceChildren(text); tell(); }
  const act = (t, f) => { const x = el('button', t); x.type = 'button'; x.onclick = f; bar.append(x); };
  act('+ Value', () => { grab(); d.push(''); draw(d.length - 1); }); act('− Value', () => { grab(); if (d.length > 1) d.pop(); draw(); }); act('Sequence', () => sequence(fillBox, null, (_, v) => { d = v; draw(); }));
  act('Paste', async () => { try { const s = await navigator.clipboard.readText(); if (s.trim()) { d = cells(s).flat(); draw(); toast('Pasted'); } } catch { grab(); asText(); text.focus(); toast('Paste into the box'); } }); act('Copy', () => { grab(); copy(d.join('\n')); }); act('Text', () => { grab(); if (text) draw(); else asText(); });
  draw(); b.append(w, bar, fillBox); b.read = () => { grab(); const r = d.slice(); while (r.length && r[r.length - 1] === '') r.pop(); const k = r.indexOf(''); if (k >= 0 && !routine.lib.startsWith('SLATEC')) throw Error(`${label}: value ${k + 1} is empty`); return r.map(c => [c === '' ? '0' : c]); }; return b;
}
/* values with equal spacing */
function sequence(host, cols, done) {
  if (host.firstChild) { host.replaceChildren(); return; } const g = el('div', undefined, 'grid4 seq'), f = {}; const add = (k, l, v) => { const w = el('label', l), i = el('input'); i.value = v; i.dataset.num = 'D'; i.inputMode = 'decimal'; i.autocomplete = 'off'; w.append(i); g.append(w); f[k] = i; }; let c = null;
  if (cols) { const w = el('label', 'column'); c = el('select'); cols.forEach((x, i) => c.append(new Option(x, i))); w.append(c); g.append(w); } add('a', 'from', '0'); add('b', 'to', '1'); add('n', 'values', '11'); const ok = el('button', 'Fill', 'go'); ok.type = 'button'; g.append(ok); host.append(g);
  ok.onclick = async () => { try { const e = async s => (await api('calc', { expression: s })).value, a = await e(f.a.value), z = await e(f.b.value), n = Math.round(await e(f.n.value)); if (!(n > 1 && n <= 5000)) throw Error('Use 2 to 5000 values'); done(c ? +c.value : 0, Array.from({ length: n }, (_, i) => String(+(i === n - 1 ? +z : +a + (z - a) * i / (n - 1)).toPrecision(15)))); host.replaceChildren(); } catch (x) { toast(x.message); } };
}
/* lists that belong together, side by side */
function groupField(as, v) {
  const cs = as.map(a => cells(v[a.n] ?? '').flat()), n = Math.max(...cs.map(c => c.length)), rows = Array.from({ length: n }, (_, i) => cs.map(c => c[i] ?? '')), names = as.map(a => a.label || a.n), b = tableField(as.map(a => a.n).join('+'), names.join(', '), 'one row per ' + (/lower|probab/.test(as[0].n) ? 'variable' : 'entry'), rows.map(r => r.join('\t')).join('\n'), { heads: as.map((a, i) => names[i] + (a.opt ? ' (optional)' : '')), fixed: true, names });
  b.names = as.map(a => a.n); b.read = () => { const d = b.grab(), r = {}; as.forEach((a, j) => { const c = d.map(q => q[j] ?? ''); while (c.length && c[c.length - 1] === '') c.pop(); const k = c.indexOf(''); if (k >= 0) throw Error(`${names[j]}: row ${k + 1} is empty`); r[a.n] = c.map(x => [x]); }); return r; }; return b;
}
const cells = s => String(s).replace(/\r/g, '').split('\n').filter(r => r.trim() !== '').map(r => r.includes('\t') ? r.split('\t').map(c => c.trim()) : r.trim().split(/\s*;\s*|\s*,\s*|\s+/));
function tableField(n, label, info, val, o) {
  const b = box(n, label, info), w = el('div', undefined, 'scroll'), bar = el('div', undefined, 'mini'), fillBox = el('div'); let d = cells(val), text = null; const heads = o.heads; const blank = () => o.fixed ? Array.from({ length: 4 }, () => heads.map(() => '')) : heads ? [heads.map(() => '')] : o.matrix ? [['', ''], ['', '']] : [[''], [''], ['']]; if (!d.length) d = blank();
  const wd = () => o.fixed ? heads.length : Math.max(...d.map(r => r.length));
  const grab = () => { if (text) d = cells(text.value); else d = [...w.querySelectorAll('tbody tr')].map(r => [...r.querySelectorAll('input')].map(i => i.value.trim())); if (!d.length) d = blank(); };
  function draw() {
    w.replaceChildren(); text = null; if (d.length * wd() > 400) { asText(); return; }
    const c = wd(), t = el('table', undefined, 'tb' + (o.fixed ? ' full' : '')), h = el('tr'); h.append(el('th', '')); for (let j = 0; j < c; j++) h.append(el('th', heads?.[j] || String(j + 1))); const th = el('thead'); th.append(h); t.append(th); const tb = el('tbody');
    d.forEach((r, i) => { const tr = el('tr'); tr.append(el('td', String(i + 1), 'h')); for (let j = 0; j < c; j++) { const td = el('td'), q = el('input'); q.value = r[j] ?? ''; q.inputMode = 'decimal'; q.dataset.num = o.cplx ? 'C' : 'D'; q.autocomplete = 'off'; q.setAttribute('aria-label', `${n} row ${i + 1} column ${j + 1}`);
      q.onpaste = e => { const s = e.clipboardData.getData('text'); if (!/[\n\t;]|\S\s+\S/.test(s.trim())) return; e.preventDefault(); grab(); cells(s).forEach((pr, a) => pr.forEach((v, z) => { while (d.length <= i + a) d.push([]); while (d[i + a].length <= j + z) d[i + a].push(''); d[i + a][j + z] = v; })); draw(); toast('Pasted'); };
      q.onkeydown = e => { if (e.key === 'Enter') { e.preventDefault(); if (i === d.length - 1) { grab(); d.push(Array(c).fill('')); draw(); } w.querySelectorAll('tbody tr')[i + 1]?.querySelectorAll('input')[j]?.focus(); } }; td.append(q); tr.append(td); } tb.append(tr); }); t.append(tb); w.append(t);
  }
  function asText() { text = el('textarea'); text.rows = 8; text.value = d.map(r => r.join('\t')).join('\n'); w.replaceChildren(text); }
  const act = (t, f) => { const x = el('button', t); x.type = 'button'; x.onclick = f; bar.append(x); };
  act('+ Row', () => { grab(); d.push(Array(wd()).fill('')); draw(); }); act('− Row', () => { grab(); if (d.length > 1) d.pop(); draw(); });
  if (!o.fixed) { act('+ Col', () => { grab(); d.forEach(r => r.push('')); draw(); }); act('− Col', () => { grab(); if (wd() > 1) d.forEach(r => r.pop()); draw(); }); }
  else act('Sequence', () => sequence(fillBox, o.names, (j, x) => { grab(); while (d.length < x.length) d.push(heads.map(() => '')); d.forEach((r, i) => { r[j] = x[i] ?? ''; }); draw(); }));
  act('Paste', async () => { try { const s = await navigator.clipboard.readText(); if (s.trim()) { d = cells(s); draw(); toast('Pasted'); } } catch { grab(); asText(); text.focus(); toast('Paste into the box with Ctrl+V'); } }); act('Copy', () => { grab(); copy(d.map(r => r.join('\t')).join('\n')); }); act('Text', () => { grab(); if (text) { draw(); } else asText(); });
  draw(); b.append(w, bar, fillBox); b.grab = () => { grab(); return d; }; b.read = () => { grab(); while (d.length && d[d.length - 1].every(c => c === '')) d.pop(); const r = d.map(x => x.map(c => c === '' ? '0' : c)); if (!d.length) d = blank(); return r; }; return b;
}
async function copy(t) { try { await navigator.clipboard.writeText(t); toast('Copied'); } catch { const a = el('textarea'); a.value = t; document.body.append(a); a.select(); document.execCommand('copy'); a.remove(); toast('Copied'); } }
$('#form').onsubmit = async e => {
  e.preventDefault(); document.activeElement?.blur(); const R = $('#results'); R.replaceChildren(el('p', 'Calculating…', 'hint wait')); $('#bRun').disabled = true;
  try {
    const v = inputs();
    let r; if (guided) { const p = {}; for (const f of guided.fields) p[f.key] = f.kind === 'number' ? num(v[f.key], f.label) : f.kind === 'table' ? v[f.key].map(q => q.map(c => f.complex ? c : num(c, f.label))) : v[f.key]; r = await work('guided_run', { id: guided.id, params: p, ...fmt() }); }
    else r = await work('run', { id: routine.id, values: v, ...fmt() });
    results(r);
  } catch (x) { R.replaceChildren(el('p', x.message, 'err')); } finally { $('#bRun').disabled = false; R.scrollIntoView({ block: 'start', behavior: 'smooth' }); }
};
const inputs = () => { const v = {}; for (const b of $('#fields').querySelectorAll('.field')) b.names ? Object.assign(v, b.read()) : v[b.dataset.n] = b.read(); return v; };
function num(s, l) { const x = Number(s); if (String(s).trim() === '' || !Number.isFinite(x)) throw Error(l + ': enter a number'); return x; }
let last = null;
const plain = x => Array.isArray(x) ? typeof x[1] === 'string' ? `${x[0]}${x[1][0] === '-' ? '' : '+'}${x[1]}i` : `${x[0]}${x[1] < 0 || Object.is(x[1], -0) ? '-' : '+'}${Math.abs(x[1])}i` : x;
const pt1 = v => typeof v === 'string' ? (Number.isFinite(+v) ? +v : null) : v;          // coordinate of a graph
const raw = (o, s) => o.k === 's' ? plain(o.v) : (o.columns ? [o.columns.join(s)] : []).concat(o.v.map(q => q.map(plain).join(s))).join('\n');
function results(r) {
  last = r; const R = $('#results'); R.replaceChildren(); const top = el('div', undefined, 'rtop'), sel = $('#fmt').cloneNode(true); top.append(el('h2', 'Results'), sel); if (r.type && r.type !== TYPES64) top.append(el('span', r.type + (r.digits && r.digits < NT.find(t => t[0] === r.type)[1] - 1 ? ` · ${r.digits} reliable digits` : ''), 'badge')); sel.removeAttribute('id'); sel.value = $('#fmt').value; sel.setAttribute('aria-label', 'Number format'); sel.onchange = async () => { $('#fmt').value = sel.value; saveFmt(); const n = await api('reformat', { outputs: last.outputs, ...fmt(), type: last.type || TYPES64 }); results({ ...last, outputs: n.outputs }); }; R.append(top);
  const s = r.outputs.filter(o => o.k === 's'), c = el('div', undefined, 'res');
  s.forEach((o, i) => { const k = el('button', undefined, 'kv' + (i ? '' : ' hero') + (String(o.d).length > 40 ? ' long xl' : String(o.d).length > 17 ? ' long' : '')); k.type = 'button'; k.title = 'Copy the value'; k.append(el('span', o.role ? o.role + ' ' + o.n : o.n), el('b', o.d === '' ? '—' : o.d)); k.onclick = () => copy(String(plain(o.v))); c.append(k); }); if (s.length) R.append(c);
  const hx = s.filter(o => o.hex); if (hx.length) { const d = el('details', undefined, 'hexs'), y = el('summary', 'IEEE 754 encoding '); y.append(el('small', r.type || TYPES64)); d.append(y); for (const o of hx) { const w = el('div', undefined, 'enc'); w.append(el('b', o.n), el('code', o.hex.replace(/(.{8})(?=.)/g, '$1 '))); w.onclick = () => copy(o.hex); d.append(w); } R.append(d); }
  if (r.outputs.length) { const m = el('div', undefined, 'mini'), act = (t, f) => { const x = el('button', t); x.type = 'button'; x.onclick = f; m.append(x); }; act('Copy all', () => copy(r.outputs.map(o => o.n + (o.k === 's' ? '\t' : '\n') + raw(o, '\t')).join('\n'))); if (s.length && s[0].t !== 'S' && s[0].t !== 'L') act('Use in the calculator', () => { vars.ans = s[0].v; store.set('vars', vars); show('calc'); cin.value = 'ans'; cin.oninput(); toast('The first value is stored as ans'); }); R.append(m); }
  if (r.plot) { const h = el('div', undefined, 'graph'); R.append(h); plot(h, r.plot); }
  for (const o of r.outputs.filter(o => o.k !== 's')) R.append(tableOut(o));
  if (r.messages.length) R.append(el('h2', 'Messages from the routine'), el('div', r.messages.join('\n'), 'msg')); if (r.outputs.length === 0 && !r.messages.length) R.append(el('p', 'The routine finished. It returns no values.', 'hint'));
  if (!guided && routine.sweep?.length) R.append(sweepBox());
}
function tableOut(o) {
  const b = el('div', undefined, 'field'), l = el('div', o.n + ' ', 'lab'), one = o.k === 'a' || !o.columns && o.v[0]?.length === 1; l.append(el('small', one ? `${o.v.length} value${o.v.length === 1 ? '' : 's'}` : `${o.v.length} × ${o.v[0]?.length ?? 0}`)); b.append(l); const w = el('div', undefined, 'scroll'); b.append(w); let lim = one ? 120 : 60;
  const fill = () => {
    w.replaceChildren(); if (one) { const g = el('ol', undefined, 'chips' + (o.d.slice(0, lim).some(q => String(q[0]).length > 26) ? ' full' : '')); o.d.slice(0, lim).forEach((q, i) => { const x = el('li'); x.append(el('span', String(i + 1)), el('b', q[0])); g.append(x); }); w.append(g); }
    else { const t = el('table', undefined, 'tb out'), h = el('tr'); h.append(el('th', '')); (o.columns || o.v[0].map((_, j) => j + 1)).forEach(x => h.append(el('th', String(x)))); t.append(h); o.d.slice(0, lim).forEach((q, i) => { const tr = el('tr'); tr.append(el('td', String(i + 1), 'h')); q.forEach(x => tr.append(el('td', x))); t.append(tr); }); w.append(t); }
    if (o.d.length > lim) { const m = el('button', `Show all ${o.d.length} rows`, 'soft'); m.type = 'button'; m.onclick = () => { lim = 1e6; fill(); }; w.append(m); }
  }; fill();
  const m = el('div', undefined, 'mini'), act = (t, f) => { const x = el('button', t); x.type = 'button'; x.onclick = f; m.append(x); }, g = el('div'); act('Copy', () => copy(raw(o, '\t'))); act('CSV', () => save(raw(o, ','), o.n + '.csv'));
  if (o.t !== 'C' && o.t !== 'S' && o.v.length > 1) act('Plot', () => { if (g.firstChild) { g.replaceChildren(); return; } const cs = one ? [{ label: o.n, x: o.v.map((_, i) => i + 1), y: o.v.map(q => pt1(q[0])) }] : null; if (cs) plot(g, { type: '2d', curves: cs }); else if (o.columns && o.v[0].length > 1) plot(g, { type: '2d', curves: o.columns.slice(1, 7).map((c, j) => ({ label: c, x: o.v.map(q => pt1(q[0])), y: o.v.map(q => pt1(q[j + 1])) })) }); else if (o.v[0].length > 1) plot(g, { type: '3d', x: o.v[0].map((_, j) => j + 1), y: o.v.map((_, i) => i + 1), z: o.v.map(q => q.map(pt1)), label: o.n }); });
  b.append(m, g); return b;
}
/* table and graph of a function while one argument varies */
function sweepBox() {
  const d = el('details', undefined, 'sweep'), w = el('div'), g = el('div', undefined, 'grid4'), out = el('div'), f = {}; d.append(el('summary', 'Table and graph of the function'), w); w.append(g, out); const add = (k, l, i) => { const q = el('label', l); q.append(i); g.append(q); f[k] = i; };
  const v = el('select'); routine.sweep.forEach(x => v.append(new Option(x))); add('variable', 'variable', v); for (const [k, l, x] of [['a', 'from', ''], ['b', 'to', ''], ['n', 'points', nt() === TYPES64 || NT.find(t => t[0] === nt())[1] < 17 ? '200' : '60']]) { const i = el('input'); i.value = x; i.inputMode = 'decimal'; i.dataset.num = 'D'; i.placeholder = 'auto'; add(k, l, i); }
  const go = el('button', 'Draw', 'go'); go.type = 'button'; g.append(go); v.onchange = () => { f.a.value = f.b.value = ''; run(); };
  const run = async () => { out.replaceChildren(el('p', 'Calculating…', 'hint')); try { const p = { id: routine.id, values: inputs(), ...fmt() }; for (const k in f) p[k] = f[k].value; const r = await work('sweep', p); out.replaceChildren(); const h = el('div', undefined, 'graph'); out.append(h); plot(h, r.plot, async (a, b) => (await api('sweep', { ...p, a, b })).plot); out.append(tableOut(r.outputs[0])); f.a.placeholder = String(+(+r.a).toPrecision(6)); f.b.placeholder = String(+(+r.b).toPrecision(6)); } catch (x) { out.replaceChildren(el('p', x.message, 'err')); } };
  go.onclick = run; d.ontoggle = () => { if (d.open && !out.firstChild) run(); }; return d;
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
  try { await loadML(); let tex = ''; let warn = ''; if (text.trim()) try { tex = (await api('to_latex', { expression: text })).latex; } catch (e) { warn = e.message + ' A new equation will replace it.'; } eqDone = done; eqCtx = { names: ctx.names || [], arrays: ctx.arrays || [], complex: ctx.t === 'C' };
    $('#eqHint').textContent = warn || (ctx.names?.length ? 'Names available: ' + ctx.names.join(', ') + (ctx.arrays?.length ? '. Use the x₁ template for the elements of ' + ctx.arrays.join(', ') + '.' : '') : 'Build the equation with the templates or type it.'); varKeys(); $('#eqFor').textContent = ctx.label ? ctx.label + ' =' : ''; $('#eq').showModal(); const m = $('#mf'); m.value = tex; m.smartMode = false; m.focus(); conv();
  } catch (e) { toast(e.message); }
}
function varKeys() {
  const h = $('#eqVars'); h.replaceChildren(); const key = (l, t) => { const b = el('button'); b.type = 'button'; b.append(l); b.onpointerdown = e => e.preventDefault(); b.onclick = () => { const m = $('#mf'); m.insert(t, { focus: true, selectionMode: 'placeholder' }); m.dispatchEvent(new Event('input')); m.focus(); }; h.append(b); }, tex = n => n.length > 1 ? `\\mathrm{${n}}` : n;
  for (const n of eqCtx.names) { if (!eqCtx.arrays.includes(n)) { key(n, tex(n)); continue; } for (const k of [1, 2, 3]) { const s = el('span', n); s.append(el('sub', String(k))); key(s, `${tex(n)}_{${k}}`); } } if (eqCtx.complex) key('i', 'i'); h.hidden = !h.firstChild;
}
let ct, cur = ''; function conv() { clearTimeout(ct); ct = setTimeout(async () => { const v = $('#mf').value; if (!v) { cur = ''; $('#eqOut').textContent = ''; return; } try { cur = (await api('from_latex', { latex: v, names: eqCtx.names, arrays: eqCtx.arrays })).expression; $('#eqOut').textContent = cur; $('#eqOk').disabled = false; } catch (e) { cur = ''; $('#eqOut').textContent = e.message; $('#eqOk').disabled = true; } }, 120); }
$('#mf').addEventListener('input', conv); $('#eqCancel').onclick = () => $('#eq').close(); $('#eqOk').onclick = () => { $('#eq').close(); if (cur) eqDone(cur); }; $('#eq').addEventListener('close', () => { try { mathVirtualKeyboard.hide(); } catch { } });
/* ------------------------------------------------ plots */
let mode = 2; const PF = { 2: 'sin(x)/x\ncos(x)*exp(-x^2/20)', 3: 'sin(sqrt(x^2 + y^2))/sqrt(x^2 + y^2)' }, PR = { 2: { a: ['x from', -12], b: ['x to', 12], n: ['points', 400] }, 3: { a: ['x from', -10], b: ['x to', 10], c: ['y from', -10], d: ['y to', 10], n: ['mesh', 45] } };
function plotForm() { $$('.seg button').forEach(b => b.classList.toggle('on', +b.dataset.m === mode)); $('#plotL').textContent = mode === 2 ? 'Functions of x, one per line. A curve (x(t), y(t)) is also accepted.' : 'z = f(x, y)'; $('#plotF').value = PF[mode]; const g = $('#plotR'); g.replaceChildren(); for (const [k, [l, v]] of Object.entries(PR[mode])) { const w = el('label', l), i = el('input'); i.value = v; i.inputMode = 'decimal'; i.dataset.num = 'D'; i.dataset.k = k; i.onchange = () => PR[mode][k][1] = i.value; w.append(i); g.append(w); } }
$$('.seg button').forEach(b => b.onclick = () => { PF[mode] = $('#plotF').value; mode = +b.dataset.m; plotForm(); draw(); });
async function draw() { PF[mode] = $('#plotF').value; $('#plotMsg').textContent = ''; const p = { expression: PF[mode], type: nt() }; $$('#plotR input').forEach(i => p[i.dataset.k] = i.value); try { const d = await work('plot' + mode, p); plot($('#plotBox'), d, mode === 2 ? async (a, b) => (await api('plot2', { ...p, a, b })) : null); } catch (e) { $('#plotMsg').textContent = e.message; } }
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
      g.save(); g.beginPath(); g.rect(L, T, W - L - Rr, H - T - B); g.clip(); D.curves.forEach((q, i) => { g.strokeStyle = g.fillStyle = COL[i % COL.length]; g.lineWidth = 2.2; if (q.dots) { q.y.forEach((y, j) => { if (y === null || q.x[j] === null) return; g.beginPath(); g.arc(X(q.x[j]), Y(y), q.y.length > 80 ? 2.2 : 3.8, 0, 7); g.fill(); }); return; } g.beginPath(); let pen = false, py; q.y.forEach((y, j) => { if (y === null || q.x[j] === null) { pen = false; return; } const Yy = Math.max(-1e4, Math.min(1e4, Y(y))); if (pen && Math.abs(Yy - py) > 3 * H) pen = false; pen ? g.lineTo(X(q.x[j]), Yy) : g.moveTo(X(q.x[j]), Yy); pen = true; py = Yy; }); g.stroke(); });
      if (cross !== null) { const x = a + (cross - L) / (W - L - Rr) * (b - a); g.strokeStyle = css('--mut'); g.lineWidth = 1; g.beginPath(); g.moveTo(cross, T); g.lineTo(cross, H - B); g.stroke(); D.curves.forEach((q, i) => { let n = 0, bd = 1e300; q.x.forEach((t, j) => { if (t !== null && q.y[j] !== null && Math.abs(t - x) < bd) { bd = Math.abs(t - x); n = j; } }); g.fillStyle = COL[i % COL.length]; g.beginPath(); g.arc(X(q.x[n]), Y(q.y[n]), 4, 0, 7); g.fill(); g.textAlign = cross > W / 2 ? 'right' : 'left'; g.fillText(`${lab(q.x[n])}, ${lab(q.y[n])}`, cross + (cross > W / 2 ? -8 : 8), T + 14 + 15 * i); }); } g.restore();
    }; const leg = el('div', undefined, 'hint'); data.curves.forEach((q, i) => { const s = el('span', (q.dots ? '● ' : '━ ') + q.label + '  '); s.style.color = COL[i % COL.length]; leg.append(s); }); host.append(leg, el('p', 'Drag to move, pinch or scroll to zoom, tap to read values, double tap to reset.', 'hint'));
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
$$('#pad button').forEach(b => { b.onpointerdown = e => e.preventDefault(); b.onclick = () => { if (!ni) return; const k = b.dataset.k; let v = ni.value; if (k === 'next') { const a = $$('#fields input,#fields select,#fields textarea,#plotR input,.sweep input').filter(x => x.offsetParent); a[(a.indexOf(ni) + 1) % a.length].focus(); return; } if (k === 'clear') v = ''; if (k === 'sign') v = v.startsWith('-') ? v.slice(1) : '-' + v; if (k === 'e') v = /e/i.test(v) ? v : (v || '1') + 'e'; if (k === 'nsign') v = /e/i.test(v) ? v.replace(/e([+-]?)/i, (_, s) => 'e' + (s === '-' ? '' : '-')) : (v || '1') + 'e-'; if (k === 'i') v += 'i'; ni.value = v; ni.dispatchEvent(new Event('change')); ni.focus(); }; });
/* ------------------------------------------------ settings and help */
function saveFmt() { store.set('fmt', fmt()); demo(); } async function demo() { try { const r = await api('calc', { expression: '12345.678901', ...fmt() }); $('#fmtDemo').textContent = 'Example: 12345.678901 is shown as ' + r.display; } catch { } }
$('#fmt').onchange = $('#dig').onchange = saveFmt; const F0 = store.get('fmt', null); if (F0) { $('#fmt').value = F0.format; $('#dig').value = F0.digits; }
const HELP = [['Numerical types', 'The real numbers follow the standard IEEE 754: binary16, binary32, binary64, binary128, binary256, decimal32, decimal64 and decimal128. Choose the type in the bar at the top. The default is binary64. Every operation of the routine is rounded to the chosen type, and constants, tolerances and limits change with it. The decimal types store numbers such as 0.1 exactly. The results show the type and the number of digits that are reliable. In binary16, binary32 and decimal32 the special functions are calculated in binary64 and rounded once.'], ['Calculator', 'Type or tap an expression and press =. Use ^ for powers, ans for the last result and name = value to keep a variable. integral(f, x, a, b), sum(f, k, a, b), prod(f, k, a, b), diff(f, x, x0) and solve(f, x, a, b) are available, as well as every library function that takes only numbers, such as dgamma(4.5).'], ['Library', 'Open a class or search by name or purpose. Each form opens with an example. Change the values and press Calculate. Clear empties the form. Documentation shows the meaning of each argument.'], ['Functions', 'Write one expression, such as exp(-x^2), when the routine needs a value. When it needs several values, write one assignment per line, such as fvec[1] = x[1]^2 - x[2]. Tap an equation, or the √x button, to change it in the equation editor. Text shows the same lines as text. Conditions (value if x > 0 else 0) and loops (for i in range(1, n+1):) are accepted.'], ['Tables', 'Copy cells from a spreadsheet and paste them into the first cell with Ctrl+V or the Paste button. Results are copied in the same way. Sequence fills a list with equally spaced values. Fields accept expressions such as 2*pi. Complex numbers are written as 1.5-2i.'], ['Results', 'Tap a value to copy it with all its digits. Functions of numbers also show a table and a graph in which one argument varies.'], ['Leading dimensions', 'LDA, NM and similar arguments are the number of rows of the table. INCX and INCY are the steps between elements and are usually 1.']];
for (const [t, x] of HELP) { const d = el('details'), p = el('p', x); p.style.padding = '0 12px'; d.append(el('summary', t), p); $('#help').append(d); }
/* ------------------------------------------------ start */
(async () => {
  try { const r = await fetch('api/ping'); server = r.ok && (await r.text()) === 'nml'; } catch { }
  if (!server) startWorker(); plotForm(); $('#sub').textContent = 'Starting Python…';
  if (!server && 'serviceWorker' in navigator && location.protocol === 'https:') navigator.serviceWorker.register('sw.js').catch(() => { });
  index = await api('index'); $('#about').textContent = `Version ${index.version}. ${index.routines.filter(r => r[5].startsWith('SLATEC')).length} routines converted from the SLATEC library and ${index.routines.filter(r => r[5].startsWith('GSL')).length} forms for the converted GNU Scientific Library 2.9 and ${index.routines.filter(r => r[5].startsWith('Boost')).length} for the converted Boost.Math 1.93.0. Licence: MIT for the program and the SLATEC part; Boost Software License 1.0 for the part converted from Boost.Math; GNU General Public License, version 3 or later, for the part converted from the GNU Scientific Library. The arithmetic of the numerical types uses mpmath (BSD licence) for the elementary functions. No warranty. Source: github.com/paamjr1967/Numerical_Methods_Library. Python runs ${server ? 'on the local server' : 'inside this browser'}.`; heading(); menu(); demo(); draw(); window.nmlReady = true;
})();
