import os
OUTDIR = os.environ.get('NML_OUT', '../../src')
import sys, os, shutil, traceback
exec(open('load_library.py').read())
SRC = {n for n, u in lib.units.items() if '/chk/' not in u.file}
HAND = {'D1MACH','R1MACH','I1MACH','XERHLT','FDUMP'}
OUT = OUTDIR + '/nmlib/routines'; CHK = OUTDIR + '/nmlib/checks'
for d in (OUT, CHK):
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d); open(d + '/__init__.py', 'w').write('')
fail = []; nlines = 0; EXT = {}
import purpose
for n, u in sorted(lib.units.items()):
    if n in HAND or n in ('I1MCR1','I1MCRA','I1MCRY'): continue
    try:
        em = Emitter(lib, u); L, G, D, pre, body = em.emit()
    except Exception as e:
        fail.append((n, type(e).__name__, str(e)[:120])); 
        if len(fail) < 4: traceback.print_exc()
        continue
    chk = n not in SRC; EXT[n] = em.externs
    if chk:
        L = [l.replace('from .', 'from ..routines.') if l.startswith('from .') and not l.startswith('from ..') and [i for i in em.imports if pyname(i) == l.split()[-1]][0] in SRC else l for l in L]
    doc = ['    """' + purpose.short(u).replace('\\', '\\\\').replace('"', "'") + '"""']
    code = '\n'.join(L + [''] * bool(L) + G + [''] * bool(G) + [D] + doc + pre + body) + '\n'
    try: compile(code, n, 'exec')
    except SyntaxError as e: fail.append((n, 'PY', str(e))); pass
    nlines += code.count('\n')
    open('%s/%s.py' % (CHK if chk else OUT, pyname(n)), 'w').write(code)
hand = {
'd1mach': 'V = (2.2250738585072014e-308, 1.7976931348623157e+308, 1.1102230246251565e-16, 2.220446049250313e-16, 0.30102999566398120)\n\ndef d1mach(_I):\n    """Return floating point machine dependent constants."""\n    return V[_I[0][_I[1]] - 1]\n',
'r1mach': 'V = (1.1754943508222875e-38, 3.4028234663852886e+38, 5.960464477539063e-08, 1.1920928955078125e-07, 0.30102999566398120)\n\ndef r1mach(_I):\n    """Return floating point machine dependent constants."""\n    return V[_I[0][_I[1]] - 1]\n',
'i1mach': 'V = (5, 6, 7, 6, 32, 4, 2, 31, 2147483647, 2, 24, -125, 128, 53, -1021, 1024)\n\ndef i1mach(_I):\n    """Return integer machine dependent constants."""\n    return V[_I[0][_I[1]] - 1]\n',
'xerhlt': 'from .._rt import LibraryError\n\ndef xerhlt(_MESSG):\n    """Abort program execution after a fatal error."""\n    raise LibraryError(_MESSG[0][_MESSG[1]].strip())\n',
'fdump': 'def fdump():\n    """Symbolic dump (disabled)."""\n    return\n'}
for k, v in hand.items(): open('%s/%s.py' % (OUT, k), 'w').write(v)
print('failures', len(fail)); print(*fail[:40], sep='\n'); print('lines', nlines, 'routines', len(os.listdir(OUT))-1, 'checks', len(os.listdir(CHK))-1)
print('externals', {k: v for k, v in EXT.items() if v})
