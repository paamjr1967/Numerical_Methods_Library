"""run the original checks while recording the first successful call of every routine"""
import sys, importlib, pickle, copy, time
sys.path.insert(0, '../../src')
from nmlib import _rt
import quick_check as runchk
seen = {}; rec = {}; stack = []
def snap(a):
    if callable(a): return ('fn', a.__name__ if hasattr(a, '__name__') else 'fn', a.__module__ if hasattr(a, '__module__') else '')
    d, o = a
    if not isinstance(d, list): return ('view', None)
    return ('d', list(d[o:o+4000]))
def prof(frame, ev, arg):
    if ev != 'call' and ev != 'return': return
    co = frame.f_code; fn = co.co_filename
    if '/nmlib/routines/' not in fn: return
    n = co.co_name
    if not fn.endswith('/' + n + '.py'): return
    if ev == 'call':
        seen[n] = seen.get(n, 0) + 1
        k = rec.setdefault(n, [])
        if len(k) < 4 and seen[n] < 400:
            args = [frame.f_locals[v] for v in co.co_varnames[:co.co_argcount]]
            r = {'in': [snap(a) for a in args], 'ref': args}; k.append(r); frame.f_locals; stack.append((id(frame), n, r))
    elif stack and stack[-1][0] == id(frame):
        _, _, r = stack.pop(); r['out'] = [snap(a) for a in r.pop('ref')]; r['ret'] = arg if isinstance(arg, (int, float, complex, bool, str)) else None
t = int(sys.argv[1]); sys.setprofile(prof); runchk.run(t, 3); sys.setprofile(None)
for k in rec.values():
    for r in k: r.pop('ref', None)
pickle.dump((seen, rec), open('/tmp/trace%02d.pkl' % t, 'wb'))
