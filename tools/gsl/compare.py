"""Compares the translated functions with the original C library (shared object given as argument), bit by bit."""
import ctypes as ct, sys, random, math, json, struct, collections
SRC, LIB = sys.argv[1], sys.argv[2]; sys.path.insert(0, SRC)
from nmlib import gslrun; from nmlib.gsl import _err
L = ct.CDLL(LIB); L.gsl_set_error_handler_off(); g = gslrun.g; _err.gsl_set_error_handler_off()
class Cx(ct.Structure): _fields_ = [('re', ct.c_double), ('im', ct.c_double)]
class Rs(ct.Structure): _fields_ = [('val', ct.c_double), ('err', ct.c_double)]
T = {'D': ct.c_double, 'I': ct.c_int, 'C': Cx, 'k': ct.c_uint}; R = random.Random(7)
SIG = json.load(open(sys.argv[3]))
def bits(x): return struct.pack('<d', x) if x == x else b'nan'
def pool(n, t):
    if t == 'I': return [0, 1, 2, 3, 5, 8, 12, 20] if not n.startswith('two') else [0, 1, 2, 3, 4, 6]
    if n in ('P', 'Q', 'p'): return [R.random() for _ in range(6)] + [1e-10, 0.5, 0.999]
    v = [R.uniform(0, 1), R.uniform(0, 1), R.uniform(0, 5), R.uniform(0, 5), R.uniform(-1, 1), R.uniform(-10, 10), R.uniform(5, 50), 0.0, 1.0, 0.5, 1e-6, 100.0]
    return v
same = tot = 0; worst = {}; st = collections.Counter(); cnt = {}; REF = {}      # a fourth argument names the file that receives reference values for the test suite
for k, c in gslrun.CATALOG.items():
    if 'natargs' not in c: continue
    ks = c['natargs']; names = [a['n'] for a in c['args']]; e = c['fn'] != k; cf = getattr(L, c['fn'])
    ctypes_ = []; ps = [p for p in SIG[c['fn']]['p']]
    for p in ps: ctypes_.append({'double': ct.c_double, 'gsl_complex': Cx, 'gsl_mode_t': ct.c_uint, 'size_t': ct.c_size_t, 'int': ct.c_int, 'unsigned int': ct.c_uint, 'unsigned long int': ct.c_ulong, 'unsigned long': ct.c_ulong, 'gsl_sf_result*': ct.POINTER(Rs)}[p[1]])
    cf.argtypes = ctypes_; rt = SIG[c['fn']]['r']; cf.restype = {'double': ct.c_double, 'gsl_complex': Cx, 'size_t': ct.c_size_t}.get(rt, ct.c_int); pf = getattr(g, c['fn']); m = 0; bad = 0; w = 0.0
    for _ in range(60):
        it = iter(names); a = []
        for q in ks: a.append(0 if q == 'k' else [R.uniform(-3, 3), R.uniform(-3, 3)] if q == 'C' else R.choice(pool(next(it), q)))
        if e: r = Rs(); s = cf(*a, ct.byref(r)); cv = (r.val, r.err)
        else: v = cf(*[Cx(*x) if isinstance(x, list) else x for x in a]); s = 0; cv = (v.re, v.im) if isinstance(v, Cx) else (float(v),)
        try:
            if e: q = g.struct('gsl_sf_result_struct'); s2 = pf(*[x for x in a], q); pv = (q.val, q.err)
            else: v = pf(*a); s2 = 0; pv = tuple(v) if isinstance(v, list) else (float(v),)
        except Exception as x: st['exception ' + k + ' ' + repr(x)[:80] + str(a)] += 1; bad += 1; continue
        tot += 1; m += 1
        if m <= 6: REF.setdefault(k, []).append([a, [x.hex() for x in map(float, cv)], s])
        if s != s2: st['status ' + k] += 1
        if s in (1,): same += 1; continue
        if all(bits(x) == bits(y) for x, y in zip(cv, pv)): same += 1
        else:
            bad += 1; d = max((abs(x - y)/max(abs(x), 1e-300) if math.isfinite(x) and math.isfinite(y) else (0 if x == y else 9e9)) for x, y in zip(cv[:1] if e else cv, pv)); w = max(w, d)
    cnt[k] = bad
    if bad: worst[k] = (bad, w)
print('functions', len(cnt), 'identical in all', sum(not b for b in cnt.values()), 'evaluations', tot, 'identical', same)
for k, v in sorted(worst.items(), key=lambda q: -q[1][1])[:40]: print(k, v)
for k, v in st.most_common(25): print(v, k)
if len(sys.argv) > 4: json.dump(REF, open(sys.argv[4], 'w'), separators=(',', ':'))
