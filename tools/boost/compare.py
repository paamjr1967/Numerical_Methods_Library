"""Compares the scalar functions with the C++ library, bit for bit.  usage: compare.py work n [filter] [reference file]"""
import ctypes, json, sys, random, math, struct, time, collections, os, signal, pickle
W, N = sys.argv[1], int(sys.argv[2]); flt = sys.argv[3] if len(sys.argv) > 3 else ''
sys.path.insert(0, W + '/out'); from boost import api
L = ctypes.CDLL(W + '/libref.so'); M = [m for m in json.load(open(W + '/meta.json')) if m['kind'] == 's' and flt in m['name']]
def num(v, t): return complex(v.replace('i', 'j')) if t == 'c' else int(v) if t in ('i', 'u') else float(v)
def vary(v, t, rnd, i):
    if i == 0: return v
    if t in ('i', 'u'):
        w = rnd.choice([v + rnd.randint(-3, 3), rnd.randint(0, 12), rnd.randint(0, 60), v]); return max(w, 0) if t == 'u' else rnd.choice([w, w, w, -w])
    if t == 'c': return complex(vary(v.real, '', rnd, 1), vary(v.imag, '', rnd, 1))
    r = rnd.random()
    if r < .45: return v*rnd.uniform(.3, 1.9)
    if r < .6: return rnd.uniform(0, 1)
    if r < .75: return rnd.uniform(-5, 5)
    if r < .9: return rnd.choice([-1, 1, 1, 1])*10**rnd.uniform(-6, 3)
    return float(rnd.choice([0, 1, 2, .5, -1, 10, 3, 1e-12, 150, -2.5]))
class Slow(Exception): pass
def al(*a): raise Slow()
bits = lambda x: struct.pack('d', x)
def work(m, start, out):
    """results are appended to the file `out`; the alarm ends the process when the C++ function does not return"""
    f = getattr(api, m['name']); g = getattr(L, 'w_' + m['name']); rnd = random.Random(m['name']); base = [num(v, q[1]) for v, q in zip(m['ex'], m['args'])]
    for i in range(N):
        a = [vary(v, q[1], rnd, i if rnd.random() < .8 else 0) for v, q in zip(base, m['args'])]; c = []
        if i < start: continue
        for x in a: c += [x.real, x.imag] if isinstance(x, complex) else [float(x)]
        A = (ctypes.c_double*len(c))(*c); R = (ctypes.c_double*2)()
        out.write(pickle.dumps(('try', i, a))); out.flush(); signal.signal(signal.SIGALRM, signal.SIG_DFL); signal.alarm(3); s = g(A, R); signal.alarm(0)
        signal.signal(signal.SIGALRM, al); signal.setitimer(signal.ITIMER_REAL, 5); t = time.time()
        try: v = f(*a); p = 0
        except Slow: v = 'slow'; p = 3
        except ArithmeticError as e: v = str(e); p = 1
        except BaseException as e: v = type(e).__name__ + ' ' + str(e)[:90]; p = 2
        finally: signal.setitimer(signal.ITIMER_REAL, 0)
        out.write(pickle.dumps(('res', i, a, s, list(R), p, v, time.time() - t))); out.flush()
def run(m):
    r = []; start = 0
    while start < N:
        fn = os.path.join(W, 'cmp_' + m['name']); pid = os.fork()
        if pid == 0:
            try:
                with open(fn, 'wb') as o: work(m, start, o)
            finally: os._exit(0)
        os.waitpid(pid, 0); last = None
        with open(fn, 'rb') as o:
            while True:
                try: q = pickle.load(o)
                except EOFError: break
                if q[0] == 'res': r.append(q[1:]); start = q[1] + 1; last = None
                else: last = q
        os.remove(fn)
        if last: r.append((last[1], last[2], 'hang', None, 0, None, 0)); start = last[1] + 1
        elif start < N: break
    return m, r
if __name__ == '__main__':
    from concurrent.futures import ThreadPoolExecutor
    same = tot = stat = exc = ident = 0; worst = []; bad = collections.Counter(); REF = {}; slow = []
    with ThreadPoolExecutor(2) as P: rs = list(P.map(run, M))
    for m, r in rs:
        ok = True; tm = 0
        for i, a, s, R, p, v, dt in r:
            if s == 'hang': bad['the C++ function does not return: %s %r' % (m['name'], a)] += 1; continue
            tot += 1; tm = max(tm, dt)
            if p == 3: slow.append((9, m['name'], a)); continue
            if p == 2: exc += 1; ok = False; bad['%s %s %r' % (m['name'], v, a)] += 1; continue
            if s != p: stat += 1; ok = False; bad['status %s C++ %d Python %d %r %r' % (m['name'], s, p, a, v if s else R[0])] += 1; continue
            if len(REF.setdefault(m['name'], [])) < 6: REF[m['name']].append([[[x.real, x.imag] if isinstance(x, complex) else x for x in a], None if s else [R[0].hex(), R[1].hex()] if m['ret'] == 'C' else [R[0].hex()]])
            if s: same += 1; continue
            q = 0
            for x, y in zip([v.real, v.imag] if m['ret'] == 'C' else [float(v)], R):
                if bits(x) == bits(y) or x != x and y != y: continue
                q = max(q, abs(x - y)/max(abs(y), 1e-300) if math.isfinite(x) and math.isfinite(y) else 9e9, 1e-320)
            if q == 0: same += 1
            else: ok = False; worst.append((q, m['name'], a, v, R))
        ident += ok
        if tm > .1: slow.append((round(tm, 2), m['name']))
    worst.sort(key=lambda w: -w[0])
    print(len(M), 'functions,', tot, 'evaluations,', same, 'identical,', len(worst), 'different,', stat, 'status,', exc, 'exceptions;', ident, 'functions identical in all'); by = collections.Counter(w[1] for w in worst); seen = set()
    for w in worst:
        if w[1] in seen: continue
        seen.add(w[1]); print('%.1e' % w[0], by[w[1]], *w[1:]) if len(seen) < 60 else None
    for k, v in list(bad.items())[:70]: print(v, k)
    print('slow', sorted(slow, key=lambda q: -q[0])[:20])
    if len(sys.argv) > 4: json.dump(REF, open(sys.argv[4], 'w'), separators=(',', ':'))
