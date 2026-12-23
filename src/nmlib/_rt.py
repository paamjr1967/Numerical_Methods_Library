"""Run-time support for the translated routines (standard library only)."""
import math, cmath
from math import sqrt, sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, atan2, log, log10
from cmath import sqrt as csqrt, exp as cexp, sin as csin, cos as ccos, log as clog

class LibraryError(ArithmeticError):
    """Fatal condition reported by a library routine."""
class LibraryStop(LibraryError): pass

INF = float('inf')
def exp(x):
    try: return math.exp(x)
    except OverflowError: return INF
def _idiv(a, b):
    q = a//b
    return q + 1 if q < 0 and q*b != a else q
def _imod(a, b): 
    r = a % b
    return r - b if r and (a < 0) != (b < 0) else r
def _fmod(a, b): return math.fmod(a, b)
def _ipow(a, b): return a**b if b >= 0 else (1 if a == 1 else (0 if abs(a) > 1 else (-1 if b & 1 else 1)))
def _pow(a, b):
    try: r = a**b
    except OverflowError: return INF if not (isinstance(a, float) and a < 0 and b % 2) else -INF
    except ZeroDivisionError: raise ZeroDivisionError('zero raised to a negative power')
    if isinstance(r, complex) and not isinstance(a, complex) and not isinstance(b, complex): raise ValueError('negative number raised to a real power')
    return r
def _sign(a, b): return math.copysign(a, b)
def _isign(a, b): return abs(a) if b >= 0 else -abs(a)
def _dim(a, b): return a - b if a > b else a*0
def _nint(x): return int(math.floor(x + 0.5)) if x >= 0 else -int(math.floor(-x + 0.5))
def _aint(x): return float(math.trunc(x))
def _anint(x): return float(_nint(x))
def _dprod(a, b): return a*b
def _index(s, t): return s.find(t) + 1
def _lge(a, b): return _scmp(a, b) >= 0
def _lgt(a, b): return _scmp(a, b) > 0
def _lle(a, b): return _scmp(a, b) <= 0
def _llt(a, b): return _scmp(a, b) < 0
def _scmp(a, b):
    a = a.rstrip(' '); b = b.rstrip(' ')
    return (a > b) - (a < b)
def _pad(s, n): return s[:n].ljust(n)
def _setsub(s, lo, hi, v):
    hi = len(s) if hi is None else hi; n = hi - lo + 1
    return s[:lo-1] + v[:n].ljust(n) + s[hi:] if n > 0 else s
def _drange(a, b, s):
    if s == 0: raise ValueError('zero DO increment')
    return range(a, b + (1 if s > 0 else -1), s)
def _frange(a, b, s):
    x = a
    for _ in range(max(int((b - a + s)/s), 0)): yield x; x += s

class _RealView:
    """complex storage seen as consecutive real pairs"""
    __slots__ = ('d',)
    def __init__(self, d): self.d = d
    def __getitem__(self, i): z = complex(self.d[i >> 1]); return z.imag if i & 1 else z.real
    def __setitem__(self, i, v):
        z = complex(self.d[i >> 1]); self.d[i >> 1] = complex(z.real, v) if i & 1 else complex(v, z.imag)
class _ComplexView:
    """real storage seen as complex numbers"""
    __slots__ = ('d', 'o')
    def __init__(self, d, o): self.d = d; self.o = o
    def __getitem__(self, i): k = self.o + 2*i; return complex(self.d[k], self.d[k+1])
    def __setitem__(self, i, v): k = self.o + 2*i; v = complex(v); self.d[k] = v.real; self.d[k+1] = v.imag
def _rview(d, o): return (d.d, d.o + 2*o) if isinstance(d, _ComplexView) else (_RealView(d), 2*o)
def _cview(d, o): return (d.d, o >> 1) if isinstance(d, _RealView) else (_ComplexView(d, o), 0)

_commons = {}
def _common(name, n):
    c = _commons.setdefault(name, [])
    if len(c) < n: c.extend([0]*(n - len(c)))
    return c
def _stop(name): raise LibraryStop('execution stopped in ' + name)

def _intrinsic(name):
    f = {'EXP': exp, 'DEXP': exp, 'SIN': sin, 'DSIN': sin, 'COS': cos, 'DCOS': cos, 'TAN': tan, 'DTAN': tan, 'SQRT': sqrt, 'DSQRT': sqrt,
         'ALOG': log, 'DLOG': log, 'LOG': log, 'ALOG10': log10, 'DLOG10': log10, 'ABS': abs, 'DABS': abs, 'ATAN': atan, 'DATAN': atan,
         'SINH': sinh, 'COSH': cosh, 'TANH': tanh, 'DSINH': sinh, 'DCOSH': cosh, 'DTANH': tanh, 'ASIN': asin, 'ACOS': acos, 'DASIN': asin, 'DACOS': acos,
         'CEXP': cexp, 'CSIN': csin, 'CCOS': ccos, 'CLOG': clog, 'CSQRT': csqrt, 'CABS': abs}[name]
    return lambda *a: f(*[x[0][x[1]] for x in a])

externals = {}
def _external(name):
    try: return externals[name.upper()]
    except KeyError: raise LibraryError('the user-supplied procedure %s has not been defined' % name)

# ---------------------------------------------------------------- formatted I/O
def _parse_format(f):
    """format text -> nested list of (repeat, item)"""
    pos = 0; n = len(f)
    def group():
        nonlocal pos
        out = []
        while pos < n:
            c = f[pos]
            if c == ')': pos += 1; return out
            if c in ' ,': pos += 1; continue
            if c == "'":
                b = ''; pos += 1
                while pos < n:
                    if f[pos] == "'":
                        if pos+1 < n and f[pos+1] == "'": b += "'"; pos += 2; continue
                        break
                    b += f[pos]; pos += 1
                pos += 1; out.append((1, ('S', b))); continue
            if c == '/': out.append((1, ('/',))); pos += 1; continue
            if c == ':': out.append((1, (':',))); pos += 1; continue
            j = pos + (c in '+-')
            while j < n and (f[j].isdigit() or f[j] == ' '): j += 1
            num = f[pos:j].replace(' ', ''); num = int(num) if num not in ('', '+', '-') else None
            pos = j; c = f[pos].upper(); pos += 1
            if c == '(': out.append((num or 1, group())); continue
            if c == 'H': out.append((1, ('S', f[pos:pos+num]))); pos += num; continue
            if c == 'X': out.append((1, ('S', ' '*(num or 1)))); continue
            if c == 'P': out.append((1, ('P', num or 0))); continue
            if c in 'SB' or (c == 'T'):
                if pos < n and f[pos].upper() in 'PSNZLR' : c += f[pos].upper(); pos += 1
                if c[0] != 'T': continue
            m = ''
            while pos < n and (f[pos].isdigit() or f[pos] in '. ' or (f[pos] in 'Ee' and c in 'EGD')): m += f[pos]; pos += 1
            m = m.replace(' ', '').upper(); m, _, e = m.partition('E'); w, _, d = m.partition('.')
            out.append((num or 1, (c, int(w) if w else 0, int(d) if d else None, int(e) if e else None)))
        return out
    return group()
def _efmt(x, w, d, e, P, ch='E'):
    if x != x: return 'NaN'.rjust(w)
    if abs(x) == INF: return ('Infinity' if w >= 8 else 'Inf').rjust(w)
    sg = '-' if math.copysign(1, x) < 0 else ''
    x = abs(x); k = max(P, 0); 
    if x == 0: dig = '0'*(d + 2); ex = 0
    else:
        nd = d + 1 if P > 0 else d + P
        s = '%.*e' % (max(nd - 1, 0), x); mant, _, xx = s.partition('e'); dig = mant.replace('.', ''); ex = int(xx) + 1 - P
    if P > 0: body = dig[:P] + '.' + dig[P:d+1]
    else: body = '0.' + '0'*(-P) + dig[:d+P]
    es = '%s%s%0*d' % (ch, '-' if ex < 0 else '+', e or 2, abs(ex)) if abs(ex) < 100 or e else '%s%03d' % ('-' if ex < 0 else '+', abs(ex))
    r = sg + body + es
    if len(r) > w and body.startswith('0.'): r = sg + body[1:] + es
    return r.rjust(w) if len(r) <= w else '*'*w
def _ffmt(x, w, d):
    if x != x: return 'NaN'.rjust(w)
    if abs(x) == INF: return 'Inf'.rjust(w)
    r = '%.*f' % (d, x) + ('.' if d == 0 else '')
    if len(r) > w and w: r = r.replace('0.', '.', 1) if r.lstrip('-').startswith('0.') else r
    return r if not w else (r.rjust(w) if len(r) <= w else '*'*w)
def _fmt1(it, v, P):
    c, w, d, e = it
    if c == 'I':
        s = str(int(v)); s = s if d is None else ('-' if v < 0 else '') + str(abs(int(v))).rjust(d, '0'); return s.rjust(w) if len(s) <= w or not w else '*'*w
    if c == 'A':
        s = v if isinstance(v, str) else str(v); return s if not w else (s[:w] if len(s) >= w else s.rjust(w))
    if c == 'L': return ('T' if v else 'F').rjust(w)
    if isinstance(v, str): return v
    if c == 'F': return _ffmt(v*10.0**P, w, d or 0)
    if c == 'G':
        a = abs(v)
        if isinstance(v, int) and not isinstance(v, bool) and d is None: return str(v).rjust(w)
        if a != 0 and (a < 0.1 or a >= 10.0**d): return _efmt(v, w, d, e, P)
        k = 0 if a == 0 else int(math.floor(math.log10(a))) + 1; n = (e or 2) + 2
        return _ffmt(v, w - n, max(d - k, 0) if a else d - 1) + ' '*n
    return _efmt(float(v), w, d or 0, e, P, 'D' if c == 'D' else 'E')
_cache = {}
def _split_complex(items):
    out = []
    for x in items:
        if isinstance(x, complex): out += [x.real, x.imag]
        else: out.append(x)
    return out
class _Reader:
    def __init__(self, vals=None, text=None, fmt=None): self.v = iter(vals or []); self.text = text; self.fmt = fmt; self.pos = 0; self.it = None
    def next(self, t):
        if self.text is None: return next(self.v)
        if self.it is None: self.it = self._walk()
        if t == 'C': return complex(self.next('R'), self.next('R'))
        s = next(self.it)
        if t == 'S': return s
        s = s.strip()
        if t == 'I': return int(s or 0)
        if t == 'L': return s.upper().lstrip('.').startswith('T')
        return float((s or '0').upper().replace('D', 'E'))
    def _walk(self):
        lines = self.text if isinstance(self.text, list) else [self.text]
        if self.fmt in (None, '*'):
            for l in lines: yield from l.replace(',', ' ').split()
            return
        f = _parse_format(self.fmt.strip()[1:-1] if self.fmt.strip().startswith('(') else self.fmt); k = 0; line = lines[0] if lines else ''; p = 0
        def flat(g):
            for r, it in g:
                for _ in range(r):
                    if isinstance(it, list): yield from flat(it)
                    else: yield it
        while True:
            for it in flat(f):
                if it[0] == '/': k += 1; line = lines[k]; p = 0
                elif it[0] == 'S': p += len(it[1])
                elif it[0] in 'IFEDGAL': yield line[p:p+it[1]] if it[1] else line[p:]; p += it[1] or len(line)
            k += 1; line = lines[k] if k < len(lines) else ''; p = 0
            if k >= len(lines): raise LibraryError('end of input data')

class IO:
    """Units are kept in memory; formatted output is collected in ``log``."""
    def __init__(self): self.log = []; self.files = {}; self.pos = {}; self.input = []; self.echo = False
    def reset(self): self.log = []; self.files = {}; self.pos = {}
    def sformat(self, fmt, items):
        items = _split_complex(items)
        if fmt == '*': return ' ' + ' '.join(str(x) for x in items)
        f = _cache.get(fmt)
        if f is None:
            s = fmt.strip(); f = _cache[fmt] = _parse_format(s[1:] if s.startswith('(') else s)
        lines = ['']; it = iter(items); left = [len(items)]; P = [0]
        class Done(Exception): pass
        def run(g):
            for r, x in g:
                for _ in range(r):
                    if isinstance(x, list): run(x); continue
                    c = x[0]
                    if c == 'S': lines[-1] += x[1]
                    elif c == '/': lines.append('')
                    elif c == ':': 
                        if not left[0]: raise Done
                    elif c == 'P': P[0] = x[1]
                    elif c == 'T': lines[-1] = lines[-1][:x[1]-1].ljust(x[1]-1)
                    elif c == 'TR': lines[-1] += ' '*x[1]
                    elif c == 'TL': lines[-1] = lines[-1][:-x[1]]
                    else:
                        if not left[0]: raise Done
                        left[0] -= 1; lines[-1] += _fmt1(x, next(it), P[0])
        try:
            run(f); last = f
            if left[0]:
                gs = [i for i, (r, x) in enumerate(f) if isinstance(x, list)]; last = f[gs[-1]:] if gs else f
            while left[0]:
                n = left[0]; lines.append(''); run(last)
                if left[0] == n: break
        except Done: pass
        return '\n'.join(lines)
    def write(self, unit, fmt, items, rec=None):
        if rec is not None: self.files.setdefault(unit, {})[rec] = list(items); return
        if fmt is None: 
            f = self.files.setdefault(unit, []); p = self.pos.get(unit, len(f)); f[p:] = [list(items)]; self.pos[unit] = p + 1; return
        s = self.sformat(fmt, items)
        if unit in self.files and isinstance(self.files[unit], list): self.files[unit] += s.split('\n')
        else:
            self.log += s.split('\n')
            if self.echo: print(s)
    def read(self, unit, fmt, rec=None):
        if rec is not None: return _Reader(self.files[unit][rec])
        if fmt is None:
            p = self.pos.get(unit, 0); self.pos[unit] = p + 1; return _Reader(self.files[unit][p])
        if unit in self.files: p = self.pos.get(unit, 0); src = self.files[unit][p:]; self.pos[unit] = p + 1
        else: src = self.input
        return _Reader(text=src or ['0'], fmt=fmt)
    def rewind(self, unit): self.pos[unit] = 0
    def backspace(self, unit): self.pos[unit] = max(self.pos.get(unit, 0) - 1, 0)
    def close(self, unit): self.files.pop(unit, None); self.pos.pop(unit, None)
    def open(self, unit): self.files.setdefault(unit, {})
    def endfile(self, unit): pass
_io = IO()
