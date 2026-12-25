"""Compares the complete problems (forms) with the C++ library, bit for bit; the user functions are the same callbacks.  usage: compalg.py work variations [filter] [reference file]"""
import ctypes as ct, json, sys, random, math, struct, time, collections, itertools, signal, os
W, N = sys.argv[1], int(sys.argv[2]); flt = sys.argv[3] if len(sys.argv) > 3 else ''
sys.path[:0] = [W + '/out', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src')]
from boost import api; from nmlib import expr, boostrun
L = ct.CDLL(W + '/libref.so'); L.a_msg.restype = ct.c_char_p; L.a_out.restype = ct.POINTER(ct.c_double)
D = ct.c_double; P = ct.POINTER(D); T1 = ct.CFUNCTYPE(D, D); T2 = ct.CFUNCTYPE(D, D, D); TV = ct.CFUNCTYPE(D, P, ct.c_long); TVV = ct.CFUNCTYPE(None, P, ct.c_long, P); TC = ct.CFUNCTYPE(None, D, D, P)
def num(s, t): return complex(expr.compile_expr(s, [])()) if t == 'C' else int(s) if t == 'I' else float(expr.compile_expr(s, [])()) if s else math.nan
def user(text, sig):
    """-> (python function for the translation, C callback)"""
    a = sig['args']; f = boostrun.compile_user(text, sig)
    if sig['kind'] == 'S':
        def c(x, n, r):
            for i, v in enumerate(f(x[:n])): r[i] = v
        return f, TVV(c)
    if a[0]['k'] == 'a': return f, TV(lambda x, n: f(x[:n]))
    if a[0]['t'] == 'C':
        def c(x, y, r): v = f(complex(x, y)); r[0] = v.real; r[1] = v.imag
        return f, TC(c)
    return f, (T1 if len(a) == 1 else T2)(f)
def flat(v, o):
    if isinstance(v, complex): o += [v.real, v.imag]
    elif isinstance(v, (list, tuple)):
        o.append(float(len(v)))
        for x in v: flat(x, o)
    else: o.append(float(v) if v is not None else math.nan)
    return o
class Slow(Exception): pass
def al(*a): raise Slow()
def cases(m):
    rnd = random.Random(m['name']); ch = [range(len(a['choices'])) if 'choices' in a else [None] for a in m['args']]; base = []
    for a in m['args']:
        base.append(None if a['k'] == 'f' else [num(x, a['t']) for x in a['ex']] if a['k'] == 'a' and a['d'] == 1 else [[num(x, 'D') for x in r] for r in a['ex']] if a['k'] == 'a' else 0 if 'choices' in a else num(a['ex'], a['t']))
    for c in itertools.product(*ch):
        b = [x if y is None else y for x, y in zip(base, c)]; yield b
        for k in range(N):
            v = []
            for x, a, y in zip(b, m['args'], c):
                if y is not None or a['k'] == 'f' or rnd.random() < .5: v.append(x)
                elif a['k'] == 'a': v.append([] if a.get('opt') and rnd.random() < .4 else [z*rnd.uniform(.8, 1.2) if a['t'] == 'D' and a['d'] == 1 else z for z in x])
                elif a['t'] == 'I': v.append(max(0, x + rnd.randint(-2, 3)))
                elif x != x or math.isinf(abs(x)): v.append(x if rnd.random() < .6 else rnd.uniform(-1, 1) if x != x else 3.0)
                else: v.append(x*rnd.uniform(.7, 1.3))
            yield v
bits = lambda x: struct.pack('d', x); tot = same = 0; REF = {}; slow = []
for m in json.load(open(W + '/meta.json')):
    if m['kind'] == 'dist': m['args'] = [dict(n=a[0], k='s', t='I' if a[1] else 'D', ex=x) for a, x in zip(m['args'], m['ex'])]; m['tuple'] = False
    if m['kind'] not in ('alg', 'dist') or flt not in m['name']: continue
    F = {i: user(a['ex'], dict(a['sig'], t=a['t'])) if a['ex'] else (None, None) for i, a in enumerate(m['args']) if a['k'] == 'f'}; cb = (ct.c_void_p*20)(*[ct.cast(F[i][1], ct.c_void_p).value if i in F and F[i][1] else None for i in range(20)]); n = ok = 0; worst = 0; bad = collections.Counter(); tm = 0; g = getattr(L, 'a_' + m['name']); f = getattr(api, m['name'])
    for v in cases(m):
        n += 1; A = []
        for i, x in enumerate(v): A += [float(i)] if i in F else flat(x, [])
        s = g((D*len(A))(*A), cb); k = ct.c_long(); r = L.a_out(ct.byref(k)); R = r[:k.value] if not s else L.a_msg().decode()
        signal.signal(signal.SIGALRM, al); signal.alarm(60); t = time.time()
        try: q = f(*[F[i][0] if i in F else x for i, x in enumerate(v)]); p = 0; q = [z for y in q for z in flat(y, [])] if m['tuple'] else flat(q, [])
        except Slow: p = 3; q = 'slow'
        except ArithmeticError as e: p = 1; q = str(e)
        except Exception as e: p = 2; q = type(e).__name__ + ' ' + str(e) + ' ' + str(e.__traceback__.tb_next and (lambda tb: [tb := tb.tb_next for _ in iter(lambda: tb.tb_next, None)] and '%s:%d' % (tb.tb_frame.f_code.co_filename[-50:], tb.tb_lineno))(e.__traceback__))
        finally: signal.alarm(0)
        tm = max(tm, time.time() - t)
        if s != p: bad['status %d %d %r %r' % (s, p, [x for i, x in enumerate(v) if i not in F], q if s == 0 or p == 2 else R[:3])] += 1; continue
        if not s and len(q) != len(R): bad['length %d %d' % (len(R), len(q))] += 1; continue
        e = 0
        if not s:
            for x, y in zip(q, R):
                if bits(x) != bits(y) and not (x != x and y != y): e = max(e, abs(x - y)/max(abs(y), 1e-300) if math.isfinite(x) and math.isfinite(y) else 9e9, 1e-320)
        if n <= len(list(itertools.product(*[a.get('choices', [0]) for a in m['args']])))*(N + 1) and len(REF.setdefault(m['name'], [])) < 12 and (n - 1) % (N + 1) == 0: REF[m['name']].append([[x if i not in F else None for i, x in enumerate(v)], None if s else R])
        ok += e == 0
        if e: worst = max(worst, e); bad['different %.1e %r' % (e, [x for i, x in enumerate(v) if i not in F])[:300]] += 1
    tot += n; same += ok; print(m['name'], n, 'cases', ok, 'identical', '' if ok == n else 'worst %.1e' % worst, '%.2fs' % tm, flush=True)
    for k, c in list(bad.items())[:3]: print('     ', c, k[:420])
print(tot, 'cases', same, 'identical')
if len(sys.argv) > 4: json.dump(REF, open(sys.argv[4], 'w'), separators=(',', ':'), default=lambda z: [z.real, z.imag])
