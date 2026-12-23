import sys, time, importlib, traceback, signal
sys.path.insert(0, '../../src'); sys.setrecursionlimit(10000)
from nmlib import _rt
def run(k, kprint=2):
    import pkgutil, nmlib.checks, inspect
    class Lazy(dict):
        def __missing__(s, n):
            for p in ('checks', 'routines'):
                try: return getattr(importlib.import_module('nmlib.%s.%s' % (p, n.lower())), n.lower())
                except ModuleNotFoundError: pass
            raise KeyError(n)
    _rt.externals = Lazy(); _rt._io.reset(); _rt._io.input = [str(kprint)]
    n = 'test%02d' % k; t = time.time(); st = ''
    try: getattr(importlib.import_module('nmlib.checks.' + n), n)()
    except _rt.LibraryStop: pass
    except BaseException as e: st = traceback.format_exc()[-900:]
    log = _rt._io.log; open('/tmp/log%02d.txt' % k, 'w').write('\n'.join(log))
    ok = any('PASSED ALL' in l for l in log[-5:])
    print('%-4s test%02d %6.1fs %s' % ('PASS' if ok else 'FAIL', k, time.time()-t, st if st else ('' if ok else ' | '.join(l.strip() for l in log[-3:])[-300:])), flush=True)
if __name__ == '__main__': run(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 2)
