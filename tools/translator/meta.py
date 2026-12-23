"""signature / documentation catalogue of every routine"""
import re, json, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('load_library.py').read())
import purpose
SRC = [n for n, u in lib.units.items() if '/chk/' not in u.file and n not in ('I1MCR1','I1MCRA','I1MCRY')]
TOC = open(base+'toc').read(); TOC = TOC[TOC.index('SECTION III.'):]
SUBS = {m.group(1) for m in re.finditer(r'\*([A-Z][A-Z0-9]*)', TOC)}
def px(e, u):
    """fortran expr -> small python expression string"""
    k = e[0]
    if k == 'num': return e[1]
    if k == 'name':
        s = u.syms.get(e[1])
        if s and s.param is not None: return px(s.param, u)
        return e[1]
    if k == 'par': return '(' + px(e[1], u) + ')'
    if k == 'un': return '-' + px(e[2], u)
    if k == 'bin': return px(e[2], u) + {'/': '//'}.get(e[1], e[1]) + px(e[3], u)
    if k == 'call': return e[1].lower().replace('max0', 'max').replace('min0', 'min') + '(' + ','.join(px(a, u) for a in e[2]) + ')'
    raise ValueError(e)
def fsig(u, n, seen=()):
    """how a dummy procedure is called"""
    if (u.name, n) in seen: return None
    hits = []
    def ex(x, sub):
        if isinstance(x, (tuple, list)):
            if len(x) == 3 and x[0] == 'call' and x[1] == n: hits.append((x[2], 'F'))
            for y in x: ex(y, sub)
    def walk(l):
        for _, s in l:
            if s[0] == 'call':
                if s[1] == n: hits.append((s[2], 'S'))
                ex(s[2], 0)
            elif s[0] == 'IF':
                for c, b in s[1]: ex(c, 0); walk(b)
                if s[2]: walk(s[2])
            elif s[0] == 'DO': ex(s[2:5], 0); walk(s[5])
            elif s[0] == 'LOOP': walk(s[2])
            else: ex(s[1:], 0)
    walk(u.body)
    for a, r in u.sfuncs.values(): ex(r, 0)
    if hits:
        args, kind = hits[0]; em = Emitter(lib, u); out = []
        for i, a in enumerate(args):
            nm = a[1] if a[0] in ('name', 'call') else 'ARG%d' % (i+1); s = u.syms.get(nm) if a[0] in ('name', 'call') else None
            it = {'n': nm, 't': em.ty(a), 'k': 'a' if s and s.dims is not None else 's'}
            if s and s.dims and len(s.dims) > 1: it['ld'] = px(s.dims[0][1], u)
            if s and s.ext: it['k'] = 'f'
            out.append(it)
        # a scalar variable name that appears twice gets a suffix
        names = set()
        for it in out:
            while it['n'] in names: it['n'] += '_'
            names.add(it['n'])
        return {'kind': kind, 't': u.typ(n) if kind == 'F' else None, 'args': out}
    for callee, i, nm, whole in u.passes:
        if nm == n and callee in lib.units and i < len(lib.units[callee].args):
            r = fsig(lib.units[callee], lib.units[callee].args[i], seen + ((u.name, n),))
            if r: return r
    # passed as EXTERNAL
    def find(l):
        for _, s in l:
            stack = [s]
            while stack:
                x = stack.pop()
                if isinstance(x, (list, tuple)):
                    if len(x) >= 3 and x[0] == 'call' and isinstance(x[2], list) and x[1] in lib.units:
                        for i, a in enumerate(x[2]):
                            if a == ('name', n) and i < len(lib.units[x[1]].args):
                                r = fsig(lib.units[x[1]], lib.units[x[1]].args[i], seen + ((u.name, n),))
                                if r: return r
                    stack.extend(x)
    return find(u.body)
def prologue(u):
    t = open(u.file, errors='replace').read(); m = re.search(r'C\*\*\*BEGIN PROLOGUE.*?\n(.*?)C\*\*\*END PROLOGUE', t, re.S)
    if not m: return {}, ''
    sec = {}; cur = None
    for l in m.group(1).split('\n'):
        k = re.match(r'^C\*\*\*([A-Z ]+?)(?:\s{2,}(.*)|\s*$|\s*\((.*))$', l)
        if k: cur = k.group(1).strip(); sec[cur] = [k.group(2) or k.group(3) or '']
        elif cur: sec[cur].append(l[1:].rstrip())
    return {k: '\n'.join(v).strip('\n') for k, v in sec.items()}, ''
# ---- strict data-flow intents: a scalar assigned before any use is a pure output
STRICT = {}
for n, u in lib.units.items(): STRICT[n] = {a: False for a in u.args}
def direct(u):
    m = set()
    def lhs(x):
        if x[0] in ('name', 'call'): m.add(x[1])
        elif x[0] == 'substr': lhs(x[1])
        elif x[0] == 'ido': [lhs(q) for q in x[1]]
    def walk(l):
        for _, s in l:
            if s[0] == 'assign': lhs(s[1])
            elif s[0] == 'DO': m.add(s[1])
            elif s[0] == 'io':
                if s[1] == 'READ': [lhs(q) for q in s[3]]
                elif s[1] == 'WRITE' and s[2]['UNIT'][0] in ('name', 'substr', 'call') and Emitter(lib, u).ty(s[2]['UNIT']) == 'S': lhs(s[2]['UNIT'])
            for b in kids(s): walk(b)
    walk(u.body); return m
for n, u in lib.units.items():
    for a in direct(u) & set(u.args): STRICT[n][a] = True
ch = True
while ch:
    ch = False
    for n, u in lib.units.items():
        for callee, i, nm, whole in u.passes:
            if nm in STRICT[n] and not STRICT[n][nm]:
                cu = lib.units.get(callee) if not (callee in u.syms and u.syms[callee].dummy is not None) else None
                if cu and i < len(cu.args) and STRICT[callee][cu.args[i]]: STRICT[n][nm] = ch = True
FIRST = {}
def first(u, a):
    k = (u.name, a)
    if k in FIRST: return FIRST[k]
    FIRST[k] = 'r'
    def uses(x):
        if isinstance(x, (tuple, list)):
            if len(x) == 2 and x[0] == 'name' and x[1] == a: return 'r'
            if len(x) == 3 and x[0] == 'call' and isinstance(x[2], list):
                if x[1] == a: return 'r'
                return callargs(x[1], x[2])
            for y in x:
                r = uses(y)
                if r: return r
        return None
    def callargs(f, args):
        for y in args:
            if y != ('name', a):
                r = uses(y)
                if r: return r
        for i, y in enumerate(args):
            if y == ('name', a):
                cu = lib.units.get(f)
                if not cu or f in u.syms and u.syms[f].dummy is not None or i >= len(cu.args): return 'r'
                r = first(cu, cu.args[i])
                if r: return r
        return None
    def seq(l):
        w = None
        for _, s in l:
            k = s[0]; r = None
            if k == 'assign':
                r = uses(s[2]) or (uses(s[1][2]) if s[1][0] == 'call' else None)
                if not r and s[1][0] == 'name' and s[1][1] == a: r = 'w'
                if not r and s[1][0] == 'call' and s[1][1] == a: r = 'r'
            elif k == 'IF':
                for c, b in s[1]:
                    r = uses(c)
                    if r: break
                if not r:
                    q = [seq(b) for _, b in s[1]] + [seq(s[2]) if s[2] else None]
                    if 'r' in q: r = 'r'
                    elif all(x == 'w' for x in q): r = 'w'
                    elif 'w' in q: w = 'w'
            elif k == 'DO':
                r = uses(s[2]) or uses(s[3]) or uses(s[4])
                if not r:
                    q = seq(s[5]); r = 'r' if q == 'r' else None; w = w or q
            elif k == 'LOOP': r = seq(s[2])
            elif k == 'call': r = callargs(s[1], s[2])
            elif k == 'io': r = uses(list(s[2].values())) or (uses(s[3]) if s[1] != 'READ' else ('w' if uses(s[3]) else None))
            elif k in ('cgoto', 'arith'): r = uses(s[2] if k == 'cgoto' else s[1])
            if r: return r
        return w
    FIRST[k] = seq(u.body); return FIRST[k]
def intent(u, a):
    s = u.syms[a]
    if not STRICT[u.name][a]: return 'i'
    if s.dims is None and first(u, a) == 'w': return 'o'
    return 'io' if a in u.reads or s.dims is not None else 'o'
def nicesig(u, a, doc):
    g = fsig(u, a)
    if not g: return g
    old = [x['n'] for x in g['args']]; new = None
    for m in re.finditer(r'\b%s\s*\(([A-Z0-9, \n]+)\)' % re.escape(a), doc):
        p = [q.strip() for q in m.group(1).replace('\n', ' ').split(',')]
        if len(p) == len(old) and len(set(p)) == len(p) and all(re.match(r'^[A-Z][A-Z0-9]*$', q) for q in p): new = p; break
    if new is None and len(old) == 1 and g['args'][0]['t'] in 'RDC': new = ['X']
    if old and old[0] == 'CENTR': new = ['X'] + old[1:]
    if new:
        mp = dict(zip(old, new))
        for x, q in zip(g['args'], new):
            x['n'] = q
            if 'ld' in x: x['ld'] = mp.get(x['ld'], x['ld'])
    return g
CAT = {}
for n in SRC:
    u = lib.units[n]; sec, _ = prologue(u); args = []
    for a in u.args:
        s = u.syms[a]; it = {'n': a, 't': u.typ(a), 'i': intent(u, a)}
        if s.ext or s.used_as_func: it['k'] = 'f'; it['sig'] = nicesig(u, a, sec.get('DESCRIPTION', '') + open(u.file, errors='replace').read().replace('\nC', '\n')); it['i'] = 'i'
        elif s.dims is not None: it['k'] = 'a'; it['d'] = [[px(lo, u), px(hi, u) if hi else '*'] for lo, hi in s.dims]
        else: it['k'] = 's'
        args.append(it)
    desc = sec.get('DESCRIPTION', '')
    ind = [len(l) - len(l.lstrip()) for l in desc.split('\n')[1:] if l.strip()]; m = min(ind) if ind else 0
    desc = '\n'.join([desc.split('\n')[0]] + [l[m:] for l in desc.split('\n')[1:]]).strip('\n')
    cat = [c.strip() for c in sec.get('CATEGORY', '').replace('\n', ' ').split(',') if c.strip()]
    pur = purpose.short(u)
    CAT[pyname(n)] = {'name': n, 'purpose': pur, 'cat': cat, 'lib': sec.get('LIBRARY', 'SLATEC').strip(), 'type': re.sub(r'\s+', ' ', sec.get('TYPE', '')),
        'kind': u.kind, 'ret': u.typ(n) if u.kind == 'F' else None, 'args': args, 'user': n not in SUBS, 'doc': desc,
        'keywords': re.sub(r'\s+', ' ', sec.get('KEYWORDS', '')), 'author': re.sub(r'\s+', ' ', sec.get('AUTHOR', '')), 'refs': re.sub(r'\s+', ' ', sec.get('REFERENCES', '')).replace('(NONE)', ''),
        'calls': sorted(c.lower() for c in u.callees if c in lib.units and lib.units[c].file.find('/chk/') < 0),
        'file': os.path.basename(u.file)}
if __name__ == '__main__':
    json.dump(CAT, open('catalog.json', 'w'), separators=(',', ':'))
    print(len(CAT), 'user', sum(c['user'] for c in CAT.values()), 'size', os.path.getsize('catalog.json'))
    print('fn without sig', [(k, a['n']) for k, c in CAT.items() for a in c['args'] if a['k'] == 'f' and not a['sig']])
    print('no doc', sum(not c['doc'] for c in CAT.values()), 'fn-arg routines', sum(any(a['k'] == 'f' for a in c['args']) for c in CAT.values()))
    print(json.dumps({**CAT['dnsqe'], 'doc': CAT['dnsqe']['doc'][:300]})[:2500])
    print(sorted(n for n in SRC if len([1 for m in SRC if lib.units[m].file == lib.units[n].file]) > 1))
