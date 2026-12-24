import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import sys, os, re, json, pickle, ast as pyast, collections, shutil
sys.path.insert(0, HERE); sys.setrecursionlimit(200000)
from c2py import *
S = HOME + '/'
BADT = re.compile(r'_(float|long_double|char|uchar|short|ushort|uint|ulong|long)(_|$)')
HAND = {'gsl_error': '_err.c', 'gsl_strerror': '_err.c', 'gsl_set_error_handler': '_err.c', 'gsl_set_error_handler_off': '_err.c', 'gsl_stream_printf': '_err.c', 'gsl_warning': '_err.c', 'cblas_xerbla': '_err.c', 'gsl_ieee_env_setup': '_err.c'}
MUT = {'gsl_rng_default', 'gsl_rng_default_seed', 'gsl_check_range'}
def skip(n):
    if n == 'gsl_pow_uint' or n.startswith(('gsl_vector_uint_', 'gsl_block_uint_', '_gsl_vector_uint')): return False
    return bool(re.match(r'gsl_blas_i[sc]amax', n)) or bool(BADT.search(n)) or bool(re.match(r'gsl_blas_(s|c)(?!dsdot)[a-z]', n)) or n in HAND or n in ('gsl_blas_dsdot', 'gsl_blas_sdsdot')
_TF = lambda k: [x.replace('%(k)d', str(k)) for x in ['w = m.tree', 'lo = 0', 'hi = len(w.items)', 'o = m.data[1]', 'q = %(k)d', 'while lo < hi:', '    c = (lo + hi)//2', '    n = (w.items[c][1] - o)//q', '    a = m.i[0][m.i[1] + n]', '    b = m.p[0][m.p[1] + n]', '    if (i, j) == (a, b):', '        return w.items[c]', '    if (i, j) < (a, b):', '        hi = c', '    else:', '        lo = c + 1', 'return None']]
REP = {'tree_find': _TF(1), 'tree_int_find': _TF(1), 'tree_complex_find': _TF(2)}
_SW = ['c = size//8', 'if i != j:', '    b, o = base', '    i = o + i*c', '    j = o + j*c', '    b[i:i + c], b[j:j + c] = b[j:j + c], b[i:i + c]']
REP.update({'swap': _SW, 'copy': ['c = size//8', 'dest[0][dest[1] + i*c:dest[1] + i*c + c] = src[0][src[1] + j*c:src[1] + j*c + c]']})
TOP = {k: ['size = size + 7 & -8'] for k in ('gsl_heapsort', 'gsl_heapsort_index', 'gsl_ran_shuffle', 'gsl_ran_choose', 'gsl_ran_sample')}
PATCH = {'fft/fft.c': [('.trig = None', '.trig = ([0.0, 0.0], 0)')]}
def tus():
    L = json.load(open(W + '/tus.json'))
    def ok(f):
        d, b = f.split('/')[0], f.split('/')[-1]
        if d in ('err', 'ntuple', 'bst', 'utils', 'const'): return False
        if d == 'ieee-utils': return False
        if f == 'cblas/xerbla.c': return False
        if d == 'cblas' and (b[0] in 'sc' or b.startswith(('dsdot', 'isamax', 'icamax', 'scasum'))): return False
        if b in ('file.c',) and d in ('vector', 'matrix', 'block', 'permutation', 'combination', 'multiset', 'histogram', 'rng', 'spmatrix'): return False
        if d == 'histogram' and b == 'file2d.c': return False
        return True
    return [f for f in L if ok(f)]
def load(f, d=W + '/ast/'): return pickle.load(open(d + f.replace('/', '_') + '.pkl', 'rb'))
def modpath(f):
    p = f[:-2].replace('-', '_').split('/')
    return p if len(p) == 1 else p[:1] + [x + '_' for x in p[1:-1]] + p[-1:]
def owners(L, extra=()):
    o = dict(HAND); dup = {}
    for f in L:
        for n in load(f).ext:
            if isinstance(n, A.FuncDef) and 'static' not in (n.decl.storage or []) and not skip(n.decl.name):
                if n.decl.name in o: dup.setdefault(n.decl.name, [o[n.decl.name]]).append(f)
                o[n.decl.name] = f
            elif isinstance(n, A.Decl) and n.name and not isinstance(n.type, A.FuncDecl) and not set(n.storage or []) & {'static', 'extern'} and not skip(n.name): o[n.name] = f
    return o, dup
def head(f):
    t = open(S + f, errors='replace').read()[:3000]; c = re.findall(r'(?:Copyright|Author:|Modified|Original implementation was copyright)[^\n]*', t); a = []
    return list(dict.fromkeys(re.sub(r'\s*\*?/?\s*$', '', x) for x in c))
def relimp(f, g):
    a, b = modpath(f)[:-1], modpath(g); up = '.'*(len(a) + 1); return up + '.'.join(b[:-1]), b[-1]
def source(u, f, types):
    imp = collections.OrderedDict(); names = set()
    mods = set()
    for n in sorted(u.need):
        if n[0] == '@': mods.add(u.owner[n[1:]]); continue
        g = u.owner[n]
        if g == f: continue
        p, m = relimp(f, g); imp.setdefault(p + ('.' if p.strip('.') else '') + m, []).append(pn(n))
    loc = [x for x in u.localst if x in u.st]; pub = [x for x in u.st if u.tagpub.get(x)]
    types.update({x: u for x in pub if x not in types and not x.startswith('gsl_bst') and not u.flat(('s', x))})
    def closure(ns):
        r = set(); st = list(ns)
        while st:
            n = st.pop()
            if n in r or n not in u.st: continue
            r.add(n)
            for _, t in u.st[n]:
                while t[0] == 'a': t = t[1]
                if t[0] == 's' and not u.flat(t): st.append(t[1])
        return r
    used = closure(u.used_struct); lst = [x for x in loc if x in used and not u.flat(('s', x))]
    pubn = [x for x in used if x in pub and not u.flat(('s', x))]
    sc = u.structs(lst); sc = [x for x in sc if x[0] in lst]
    c = head(f); up = '.'*len(modpath(f))
    ds = '"""Translated from %s of the GNU Scientific Library 2.9.\n%s\nGNU General Public License, version 3 or later.\n"""' % (f, '\n'.join(c)); ds = ds.replace('\n\n', '\n')
    body = []
    for _, L in sc: body += L
    fnames = {n for n, _, _ in u.fcode} | {k for k, _ in u.data}
    later = []; first = []
    ext = {x for v in imp.values() for x in v}
    for h in u.hoist: (later if any(re.search(r'\b%s\b' % re.escape(x), h) for x in ext | set(pubn) - set()) and any(re.search(r'\b%s\b' % re.escape(x), h) for x in ext) else first).append(h)
    pend = set(ext)
    for n, v in u.data:
        nm = u.hn.get(n, pn(n)); t = '%s = %s' % (nm, v)
        if any(re.search(r'\b%s\b' % re.escape(x), v) for x in pend) or re.search(r'@', v): later.append(t); pend.add(nm)
        else: first.append(t)
    fs = []
    for n, L, st in u.fcode: fs += L
    # data that refer to functions of this module come after them
    fn = {pn(n) for n, _, _ in u.fcode}; d1 = []; d2 = []
    for t in first: (d2 if any(re.search(r'\b%s\b' % re.escape(x), t.split('=', 1)[1]) for x in fn | {q.split(' =')[0] for q in d2}) else d1).append(t)
    main = '\n'.join(body + d1 + fs + d2); lat = '\n'.join(later)
    rt = sorted(x for x in u.rt | {'_Struct', '_sarr'} if re.search(r'(?<![\w.])%s\b' % re.escape(x), main + '\n' + lat))
    pre = []
    if rt: pre.append('from %s_rt import %s' % (up, ', '.join(rt)))
    pubn = [x for x in pubn if re.search(r'(?<![\w.])%s\(' % re.escape(pn(x)), main + lat) or re.search(r', %s\)' % re.escape(pn(x)), main + lat) or re.search(r'\(%s, ' % re.escape(pn(x)), main + lat)]
    bst = [x for x in pubn if x.startswith('gsl_bst_')]; pubn = [x for x in pubn if x not in bst]
    if bst: pre.append('from %s_bst import %s' % (up, ', '.join(sorted(bst))))
    if pubn: pre.append('from %s_types import %s' % (up, ', '.join(sorted(map(pn, pubn)))))
    bot = ['from %s import %s' % (k if not k.endswith('._err') else k, ', '.join(sorted(v))) for k, v in imp.items()]
    for g in sorted(mods):
        if g == f: continue
        p, m = relimp(f, g); bot.append('from %s import %s as _%s' % (p, m, m))
    txt = '\n'.join(pre + [main] + bot + [lat])
    for a, b in PATCH.get(f, ()): txt = txt.replace(a, b)
    try: tree = pyast.parse(txt)
    except SyntaxError as e:
        open(W + '/bad.py', 'w').write(txt); L = txt.split('\n'); raise SyntaxError('%s line %s: %s' % (f, e.lineno, L[e.lineno-1][:300]))
    o = []
    for i, nd in enumerate(tree.body):
        x = pyast.unparse(nd)
        if isinstance(nd, (pyast.FunctionDef, pyast.ClassDef)): o.append('\n' + x)
        else: o.append(x)
    return ds + '\n' + '\n'.join(o) + '\n'
def main(out=W + '/out/gsl', only=None):
    L = tus(); own, dup = owners(L); own.update({x: '_bst.c' for x in re.findall(r'gsl_bst_\w+', open(HERE + '/_bst.py').read())})
    pickle.dump((own, L), open(W + '/own.pkl', 'wb'))
    if dup: print('dup', dup)
    if only is None: shutil.rmtree(out, ignore_errors=True)
    types = {}; sk = []; nf = 0; bad = 0
    for f in L:
        u = Unit(f, load(f), own, {'skip': skip, 'mutable': MUT, 'replace': REP if f in ('sort/sort.c', 'randist/shuffle.c', 'spmatrix/getset.c') else {}, 'top': TOP}).run(); sk += [(f,) + x for x in u.skipped]
        if not u.fcode and not u.data: continue
        try: t = source(u, f, types)
        except SyntaxError as e: print('SYNTAX', e); bad += 1; continue
        p = modpath(f); d = os.path.join(out, *p[:-1]); os.makedirs(d, exist_ok=True); open(os.path.join(d, p[-1] + '.py'), 'w').write(t); nf += len(u.fcode)
        for i in range(len(p)): 
            q = os.path.join(out, *p[:i], '__init__.py'); os.path.exists(q) or open(q, 'w').write('')
    txt = '"""Structures of the GNU Scientific Library 2.9 (GNU General Public License, version 3 or later)."""\nfrom ._rt import _Struct, _sarr\n'; done = set()
    for n, u in types.items():
        for m, l in u.structs([n]) if not n.startswith('gsl_bst') else ():
            if m not in done and not m.startswith('gsl_bst'): done.add(m); txt += '\n' + '\n'.join(l) + '\n'
    open(out + '/_types.py', 'w').write(txt)
    for x in ('_rt.py', '_err.py', '_bst.py'): 
        if os.path.exists(HERE + '/' + x): shutil.copy(HERE + '/' + x, out)
    json.dump({f: 1 for f in L}, open(W + '/L.json', 'w'))
    print(len(L), 'files', nf, 'functions; skipped', len(sk), 'bad', bad); json.dump(sk, open(W + '/skipped.json', 'w'))
    return sk
if __name__ == '__main__':
    sk = main()
    for x in sk[:70]: print(x)
