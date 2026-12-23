import keyword, math, re
from collections import defaultdict
from f2py77 import *

FL = 'RD'
# intrinsic -> (result type or None=type of args, python template using {0},{1})
def fcall(n): return lambda a: '%s(%s)' % (n, ', '.join(a))
INTR = {}
def I(names, rt, fn):
    for n in names.split(): INTR[n] = (rt, fn)
I('ABS', 'abs', fcall('abs')); I('IABS', 'I', fcall('abs')); I('DABS', 'D', fcall('abs')); I('CABS', 'R', fcall('abs'))
I('MAX MIN', None, None); I('MAX0 MIN0', 'I', None); I('AMAX1 AMIN1', 'R', None); I('DMAX1 DMIN1', 'D', None)
I('AMAX0 AMIN0', 'R', None); I('MAX1 MIN1', 'I', None)
I('SQRT', None, 'sqrt'); I('DSQRT', 'D', 'sqrt'); I('CSQRT', 'C', 'csqrt')
for g in 'EXP SIN COS'.split(): I(g, None, g.lower()); I('D'+g, 'D', g.lower()); I('C'+g, 'C', 'c'+g.lower())
I('LOG', None, 'log'); I('ALOG', 'R', 'log'); I('DLOG', 'D', 'log'); I('CLOG', 'C', 'clog')
I('LOG10', None, 'log10'); I('ALOG10', 'R', 'log10'); I('DLOG10', 'D', 'log10')
for g in 'TAN ASIN ACOS ATAN SINH COSH TANH ATAN2'.split(): I(g, None, g.lower()); I('D'+g, 'D', g.lower())
I('SIGN', None, '_sign'); I('DSIGN', 'D', '_sign'); I('ISIGN', 'I', '_isign')
I('MOD', None, '_mod'); I('AMOD', 'R', '_fmod'); I('DMOD', 'D', '_fmod')
I('DIM', None, '_dim'); I('IDIM', 'I', '_dim'); I('DDIM', 'D', '_dim')
I('INT IFIX IDINT', 'I', '_int'); I('NINT IDNINT', 'I', '_nint'); I('AINT', None, '_aint'); I('DINT', 'D', '_aint'); I('ANINT', None, '_anint'); I('DNINT', 'D', '_anint')
I('REAL', 'R', '_real'); I('FLOAT SNGL', 'R', '_real'); I('DBLE DFLOAT', 'D', '_real')
I('CMPLX', 'C', '_cmplx'); I('AIMAG', 'R', '_imag'); I('CONJG', 'C', '_conj'); I('DPROD', 'D', '_dprod')
I('ICHAR', 'I', 'ord'); I('CHAR', 'S', 'chr'); I('INDEX', 'I', '_index'); I('LEN', 'I', 'len')
I('LGE', 'L', '_lge'); I('LGT', 'L', '_lgt'); I('LLE', 'L', '_lle'); I('LLT', 'L', '_llt')
ISTR = {'sqrt','exp','sin','cos','log','log10','tan','asin','acos','atan','sinh','cosh','tanh','atan2','csqrt','cexp','csin','ccos','clog'}
BINOP = {'.EQ.': '==', '.NE.': '!=', '.LT.': '<', '.LE.': '<=', '.GT.': '>', '.GE.': '>='}
PREC = {'or': 1, 'and': 2, 'not': 3, 'cmp': 4, '+': 5, '*': 6, 'u': 7, '**': 8, 'a': 9}

def pyname(n):
    n = n.lower(); return n + '_' if keyword.iskeyword(n) else n

class Emitter:
    def __init__(self, lib, u):
        self.lib, self.u = lib, u; self.out = []; self.ind = 0; self.frames = []; self.imports = set(); self.rt = set()
        self.glob = []; self.tmp = 0; self.over = {}; self.used_j = False; self.externs = set(); self.warn = []
    # ------- utilities
    def w(self, s): self.out.append('    '*self.ind + s)
    def t(self, p='_t'): self.tmp += 1; return '%s%d' % (p, self.tmp)
    def static(self, e):
        """compile-time value of an expression or None"""
        k = e[0]
        if k == 'num':
            v = e[1].replace('D', 'E'); return int(v) if e[2] == 'I' else float(v)
        if k == 'str': return e[1]
        if k == 'log': return e[1]
        if k == 'par': return self.static(e[1])
        if k == 'cplx':
            a, b = self.static(e[1]), self.static(e[2]); return None if a is None or b is None else complex(a, b)
        if k == 'name':
            s = self.u.syms.get(e[1])
            if s and s.param is not None:
                v = self.static(s.param); t = self.u.typ(e[1])
                if v is None: return None
                if t in FL: v = float(v)
                elif t == 'I': v = int(v)
                elif t == 'S' and s.clen is not None:
                    n = self.static(s.clen); v = v[:n].ljust(n)
                return v
            return None
        if k == 'un':
            v = self.static(e[2]); return None if v is None else (-v if e[1] == '-' else not v)
        if k == 'bin':
            a, b = self.static(e[2]), self.static(e[3])
            if a is None or b is None: return None
            o = e[1]
            if o == '+': return a+b
            if o == '-': return a-b
            if o == '*': return a*b
            if o == '/':
                if isinstance(a, int) and isinstance(b, int): return int(a/b) if abs(a) < 2**50 else None
                return a/b
            if o == '**': return a**b
            if o == '//': return a+b
        if k == 'call' and e[1] in INTR and e[1] in ('SQRT','DSQRT','MAX','MIN','MOD'):
            v = [self.static(a) for a in e[2]]
            if None in v: return None
            return {'SQRT': math.sqrt, 'DSQRT': math.sqrt, 'MAX': max, 'MIN': min, 'MOD': lambda a, b: int(math.fmod(a, b))}[e[1]](*v)
        return None
    def lit(self, v):
        if isinstance(v, bool) or isinstance(v, (int, str)): return repr(v)
        if isinstance(v, float):
            if v == math.inf: return 'float("inf")'
            return repr(v)
        return 'complex(%r, %r)' % (v.real, v.imag)
    # ------- types
    def ty(self, e):
        k = e[0]
        if k == 'num': return e[2]
        if k in ('str', 'substr'): return 'S'
        if k == 'log': return 'L'
        if k == 'par': return self.ty(e[1])
        if k == 'cplx': return 'C'
        if k == 'name': return self.over.get(e[1], (None, None))[1] or self.u.typ(e[1])
        if k == 'call':
            n = e[1]; s = self.u.syms.get(n)
            if self.is_intr(n):
                rt = INTR[n][0]
                if rt is None: return self.join([self.ty(a) for a in e[2]])
                if rt == 'abs': t = self.ty(e[2][0]); return 'R' if t == 'C' else t
                return rt
            return self.u.typ(n)
        if k == 'un': return self.ty(e[2])
        if k == 'bin':
            if e[1] in BINOP or e[1] in ('.AND.', '.OR.', '.EQV.', '.NEQV.'): return 'L'
            if e[1] == '//': return 'S'
            return self.join([self.ty(e[2]), self.ty(e[3])])
        raise ValueError(e)
    def join(self, ts):
        for c in 'CDRI':
            if c in ts: return c
        return ts[0]
    def is_intr(self, n):
        s = self.u.syms.get(n)
        if n in self.u.sfuncs: return False
        if n not in INTR: return False
        return not (s and (s.ext or s.dims is not None or s.dummy is not None))
    # ------- storage
    def scal(self, n):
        if n in self.over: return self.over[n][0]
        s = self.u.syms[n]
        if s.store: return '%s[%s]' % (s.store, s.off)
        return n
    def strides(self, n):
        """(offset code/int, [stride codes])"""
        s = self.u.syms[n]
        return self.arr[n]
    def index(self, n, subs):
        base, off, st = self.arr[n]
        const = off if isinstance(off, int) else 0; terms = [] if isinstance(off, int) else [off]
        for x, m in zip(subs, st):
            v = self.static(x)
            if isinstance(m, int):
                # split constant part of subscripts
                y, c = x, 0
                while y[0] == 'par': y = y[1]
                while y[0] == 'bin' and y[1] in '+-':
                    c2 = self.static(y[3])
                    if c2 is None: break
                    c += c2 if y[1] == '+' else -c2; y = y[2]
                    while y[0] == 'par': y = y[1]
                if v is not None: const += v*m; continue
                const += c*m
                code, p = self.ex(y)
                if m != 1: code = (code if p >= PREC['*'] else '(%s)' % code) + '*%d' % m
                terms.append(code)
            else:
                code, p = self.ex(x)
                if v == 0: continue
                terms.append(m if v == 1 else (code if p > PREC['*'] else '(%s)' % code) + '*' + m)
        r = '+'.join(terms)
        if not r: return str(const)
        if const: r += '%+d' % const
        return r.replace('+-', '-')
    def elem(self, n, subs):
        return '%s[%s]' % (self.arr[n][0], self.index(n, subs))
    # ------- expressions: returns (code, precedence)
    def e(self, x, p=0):
        c, q = self.ex(x); return c if q >= p else '(%s)' % c
    def num(self, x, t):
        """expression converted to type t"""
        v = self.static(x); f = self.ty(x)
        if v is not None and not isinstance(v, str) and x[0] != 'name':
            if t in FL and not isinstance(v, complex): return self.lit(float(v))
        if t == f or (t in FL and f in FL): return self.e(x)
        if t in FL:
            if f == 'I': return 'float(%s)' % self.e(x)
            if f == 'C': return '%s.real' % self.e(x, 9)
        if t == 'I' and f in FL: return 'int(%s)' % self.e(x)
        if t == 'I' and f == 'C': return 'int(%s.real)' % self.e(x, 9)
        if t == 'C': return 'complex(%s)' % self.e(x)
        return self.e(x)
    def ex(self, x):
        k = x[0]
        if k == 'num': return self.lit(self.static(x)), 9
        if k == 'str': return repr(x[1]), 9
        if k == 'log': return repr(x[1]), 9
        if k == 'par': return self.ex(x[1])
        if k == 'cplx': return 'complex(%s, %s)' % (self.e(x[1]), self.e(x[2])), 9
        if k == 'name':
            n = x[1]
            if n in self.over: return self.over[n][0], 9
            s = self.u.syms.get(n)
            if s and s.param is not None:
                v = self.static(x)
                if v is None: return self.e(s.param, 9), 9
                return self.lit(v), 9 if isinstance(v, (str, complex)) or v >= 0 else 7
            if s and s.dims is not None: return self.arr[n][0], 9      # whole array (I/O)
            return self.scal(n), 9
        if k == 'substr':
            b = self.e(x[1], 9); lo = x[2]; hi = x[3]
            if lo is None: l = ''
            else:
                v = self.static(lo); l = str(v-1) if v is not None else self.e(('bin', '-', lo, ('num', '1', 'I')))
            return '%s[%s:%s]' % (b, '' if l == '0' else l, '' if hi is None else self.e(hi)), 9
        if k == 'un':
            if x[1] == '.NOT.': return 'not ' + self.e(x[2], 3), 3
            return '-' + self.e(x[2], 7), 7 if self.ex(x[2])[1] >= 7 else 6
        if k == 'bin':
            o, a, b = x[1:]
            if o in BINOP:
                if o in ('.EQ.', '.NE.') or 1:
                    if self.ty(a) == 'S':
                        ca, cb = self.e(a), self.e(b)
                        self.rt.add('_scmp'); return '_scmp(%s, %s) %s 0' % (ca, cb, BINOP[o]), 4
                return '%s %s %s' % (self.e(a, 5), BINOP[o], self.e(b, 5)), 4
            if o == '.AND.': return '%s and %s' % (self.e(a, 2), self.e(b, 3)), 2
            if o == '.OR.': return '%s or %s' % (self.e(a, 1), self.e(b, 2)), 1
            if o == '.EQV.': return 'bool(%s) == bool(%s)' % (self.e(a), self.e(b)), 4
            if o == '.NEQV.': return 'bool(%s) != bool(%s)' % (self.e(a), self.e(b)), 4
            if o == '//': return '%s + %s' % (self.e(a, 5), self.e(b, 6)), 5
            if o in '+-': return '%s %s %s' % (self.e(a, 5), o, self.e(b, 6)), 5
            if o == '*': return '%s*%s' % (self.e(a, 6), self.e(b, 7)), 6
            if o == '/':
                if self.ty(a) == 'I' and self.ty(b) == 'I':
                    v = self.static(x)
                    if v is not None: return repr(v), 9
                    self.rt.add('_idiv'); return '_idiv(%s, %s)' % (self.e(a), self.e(b)), 9
                return '%s/%s' % (self.e(a, 6), self.e(b, 7)), 6
            if o == '**':
                if self.ty(a) == 'I':
                    v = self.static(b)
                    if not (v is not None and v >= 0) and self.ty(b) == 'I': self.rt.add('_ipow'); return '_ipow(%s, %s)' % (self.e(a), self.e(b)), 9
                if self.static(b) == 2 and a[0] == 'name': c = self.e(a, 9); return '%s*%s' % (c, c), 6
                if self.ty(b) == 'I' and self.static(b) is not None: return '%s**%s' % (self.e(a, 9), self.e(b, 7)), 8
                self.rt.add('_pow'); return '_pow(%s, %s)' % (self.e(a), self.e(b)), 9
        if k == 'call': return self.func(x), 9
        raise ValueError(x)
    def func(self, x):
        n, args = x[1], x[2]; s = self.u.syms.get(n)
        if s and s.dims is not None: return self.elem(n, args)
        if n in self.u.sfuncs: return '%s(%s)' % (n, ', '.join(self.e(a) for a in args))
        if self.is_intr(n):
            rt, fn = INTR[n]
            if fn is None:
                f = 'max' if 'MAX' in n else 'min'; c = '%s(%s)' % (f, ', '.join(self.e(a) for a in args))
                ts = [self.ty(a) for a in args]
                if n[0] == 'A': return 'float(%s)' % c
                if n in ('MAX1', 'MIN1'): return 'int(%s)' % c
                return c
            if callable(fn): return fn([self.e(a) for a in args])
            t = self.ty(args[0])
            if fn == 'len' : return 'len(%s)' % self.e(args[0])
            if fn in ISTR and t == 'C' and fn[0] != 'c' or (fn in ('cos','cosh') and t == 'C'): fn = 'c' + fn
            if fn == '_mod': fn = '_imod' if t == 'I' else '_fmod'
            if fn == '_sign' and t == 'I': fn = '_isign'
            if fn == '_real':
                if t in FL: return self.e(args[0]) if args[0][0] in ('name','call','num') else '(%s)' % self.e(args[0])
                return self.num(args[0], 'R')
            if fn == '_imag': return self.e(args[0], 9) + '.imag'
            if fn == '_conj': return self.e(args[0], 9) + '.conjugate()'
            if fn == '_int': return self.e(args[0]) if t == 'I' else ('int(%s.real)' % self.e(args[0], 9) if t == 'C' else 'int(%s)' % self.e(args[0]))
            if fn == '_cmplx': return 'complex(%s)' % ', '.join(self.e(a) for a in args)
            if fn in ISTR or fn.startswith('_'): self.rt.add(fn)
            return '%s(%s)' % (fn, ', '.join(self.e(a) for a in args))
        return self.callcode(n, args)[0]
    def procref(self, n):
        s = self.u.syms.get(n)
        if s and s.dummy is not None: return '_' + n
        if n in self.lib.units and not (s and s.intr) and not (self.issrc(self.u) and not self.issrc(self.lib.units[n])):
            if n != self.u.name: self.imports.add(n)
            return pyname(n)
        if s and s.intr or n in INTR:
            self.rt.add('_intrinsic'); return '_intrinsic(%r)' % n
        self.externs.add(n); self.rt.add('_external'); return '_external(%r)' % n
    def callcode(self, n, args):
        cu = None; s = self.u.syms.get(n)
        if not (s and s.dummy is not None): cu = self.lib.units.get(n)
        post = []; al = []
        for i, a in enumerate(args):
            dt = None; mod = True; darr = False
            if cu and i < len(cu.args):
                ds = cu.syms[cu.args[i]]; dt = cu.typ(cu.args[i]); mod = ds.modified; darr = ds.dims is not None
                if ds.ext or ds.isfunc or ds.used_as_func: dt = None
            al.append(self.actual(a, dt, mod, post, darr))
        return '%s(%s)' % (self.procref(n), ', '.join(al)), post
    @staticmethod
    def issrc(u): return '/chk/' not in u.file
    def view(self, base, off, t, dt):
        if dt in ('R', 'D', 'I') and t == 'C': self.rt.add('_rview'); return '_rview(%s, %s)' % (base, off)
        if dt == 'C' and t in ('R', 'D'): self.rt.add('_cview'); return '_cview(%s, %s)' % (base, off)
        return '(%s, %s)' % (base, off)
    def actual(self, a, dt, mod, post, darr):
        k = a[0]
        if k == 'name' and a[1] not in self.over:
            n = a[1]; s = self.u.syms.get(n)
            if s is None: s = self.u.sym(n)
            if s.param is None:
                if s.ext or s.intr or s.used_as_func and not s.isfunc: return self.procref(n)
                t = self.u.typ(n)
                if s.dims is not None:
                    if s.dummy is not None and not (dt and (t == 'C') != (dt == 'C')) : return '_' + n
                    b, _, _ = self.arr[n]; o = s.off if s.dummy is None else self.dumoff(n)
                    return self.view(b, o, t, dt) if dt else '(%s, %s)' % (b, o)
                if s.store:
                    if s.dummy is not None and not (dt and (t == 'C') != (dt == 'C')): return '_' + n
                    return self.view(s.store, s.off, t, dt) if dt else '(%s, %s)' % (s.store, s.off)
                if s.dummy is not None: return '_' + n
                return '([%s], 0)' % n
        if k == 'call' and (s := self.u.syms.get(a[1])) and s.dims is not None:
            b = self.arr[a[1]][0]; o = self.index(a[1], a[2]); t = self.u.typ(a[1])
            return self.view(b, o, t, dt) if dt else '(%s, %s)' % (b, o)
        if k == 'substr' and mod and post is not None:
            v = self.t('_s'); post.append((v, a)); return ('PRE', v, self.e(a))[1]
        t = self.ty(a)
        c = self.e(a)
        if dt and (dt in FL and t == 'C' or dt == 'C' and t in FL): return self.view('[%s]' % c, 0, t, dt)
        return '([%s], 0)' % c
    def dumoff(self, n): return 'o' + n + '_'
    # ------- statements
    def assign(self, lhs, code_of):
        """code_of(type)->rhs code"""
        if lhs[0] == 'substr':
            lo = '1' if lhs[2] is None else self.e(lhs[2]); hi = 'None' if lhs[3] is None else self.e(lhs[3])
            self.rt.add('_setsub'); tgt = self.lv(lhs[1])
            self.w('%s = _setsub(%s, %s, %s, %s)' % (tgt, tgt, lo, hi, code_of('S'))); return
        t = self.ty(lhs); tgt = self.lv(lhs); c = code_of(t)
        if t == 'S':
            s = self.u.syms[lhs[1]]; self.rt.add('_pad')
            n = self.static(s.clen) if s.clen is not None else None
            c = '_pad(%s, %s)' % (c, n if n is not None else (self.e(s.clen) if s.clen is not None else 'len(%s)' % tgt))
        self.w('%s = %s' % (tgt, c))
    def lv(self, x):
        if x[0] == 'name': return self.scal(x[1])
        if x[0] == 'call': return self.elem(x[1], x[2])
        raise ValueError('lvalue %s' % (x,))
    def goto(self, l, code=None):
        for d, f in enumerate(reversed(self.frames)):
            if l in f['t']: break
        else: raise SyntaxError('goto %s unresolved' % l)
        if f['kind'] == 'm': self.w('%s = %s' % (f['p'], code or l))
        if d == 0: self.w('continue'); return
        self.used_j = True
        self.w('_j = %s' % (code or l)); self.w('break')
        for g in list(reversed(self.frames))[:d]: g['esc'].add(l)
    def after_loop(self, f):
        """propagate a pending multi-level jump after leaving python loop f"""
        if not f['esc']: return
        g = self.frames[-1]; here = [l for l in sorted(f['esc'], key=int) if l in g['t']]; away = [l for l in sorted(f['esc'], key=int) if l not in g['t']]
        if here and away:
            self.w('if _j in (%s,):' % ', '.join(here)); self.w('    _j = 0; continue'); self.w('if _j: break')
        elif here: self.w('if _j:'); self.w('    _j = 0; continue')
        else: self.w('if _j: break')
    def block(self, lst):
        labs = [l for l, s in lst if l]
        fr = self.frames[-1] if self.frames else None
        need = [l for l in labs if self.R[l]]
        # label of the last no-op of a DO body is 'continue'
        if need and lst[-1][0] and lst[-1][1][0] == 'nop' and fr and fr.get('body') is lst and fr['kind'] == 'for':
            fr['t'].add(lst[-1][0]); need = need[:-1]
        if not need:
            n = len(self.out)
            for l, s in lst: self.stmt(s)
            if len(self.out) == n: self.w('pass')
            return
        p = self.t('_p'); f = {'kind': 'm', 't': set(need), 'esc': set(), 'p': p}
        self.w('%s = 0' % p); self.w('while True:'); self.ind += 1; self.frames.append(f)
        segs = [[None, []]]
        for l, s in lst:
            if l in need: segs.append([l, []])
            segs[-1][1].append(s)
        for i, (l, ss) in enumerate(segs):
            if l is None and not ss: 
                self.w('if %s == 0: %s = %s' % (p, p, segs[1][0])); continue
            self.w('if %s == %s:' % (p, l or 0)); self.ind += 1; n = len(self.out)
            for s in ss: self.stmt(s)
            if i+1 < len(segs) and not (ss and self.jumps(ss[-1])): self.w('%s = %s' % (p, segs[i+1][0]))
            if len(self.out) == n: self.w('pass')
            self.ind -= 1
        self.w('break'); self.ind -= 1; self.frames.pop(); self.after_loop(f)
    def jumps(self, s): return s[0] in ('goto', 'return', 'stop', 'arith')
    def stmt(self, s):
        k = s[0]
        if k == 'nop': return
        if k == 'assign': self.assign(s[1], lambda t: self.num(s[2], t))
        elif k == 'IF':
            for i, (c, b) in enumerate(s[1]):
                self.w(('if ' if i == 0 else 'elif ') + self.e(c) + ':'); self.sub(b)
            if s[2]: self.w('else:'); self.sub(s[2])
        elif k == 'LOOP':
            f = {'kind': 'while', 't': {s[1]}, 'esc': set()}
            self.w('while True:'); self.ind += 1; self.frames.append(f); self.block(s[2])
            if not (s[2] and self.jumps(s[2][-1][1]) and self.out[-1].strip() in ('continue', 'break')): self.w('break')
            self.ind -= 1; self.frames.pop(); self.after_loop(f)
        elif k == 'DO': self.do(s)
        elif k == 'goto': self.goto(s[1])
        elif k == 'cgoto':
            v = self.t(); self.w('%s = %s' % (v, self.e(s[2])))
            for i, l in enumerate(s[1]): self.w('if %s == %d:' % (v, i+1)); self.ind += 1; self.goto(l); self.ind -= 1
        elif k == 'arith':
            v = self.t(); self.w('%s = %s' % (v, self.e(s[1]))); a, b, c = s[2]
            if a == b == c: self.goto(a); return
            for cond, l in ((('< 0', a), ('== 0', b), (None, c)) if a != b != c else ((('<= 0', a), (None, c)) if a == b else (('< 0', a), (None, c)))):
                if cond: self.w('if %s %s:' % (v, cond)); self.ind += 1; self.goto(l); self.ind -= 1
                else: self.goto(l)
        elif k == 'lassign': self.w('%s = %s' % (self.scal(s[2]), s[1]))
        elif k == 'agoto':
            ls = s[2] or self.assigned[s[1]]
            # all targets live in one dispatch loop
            fr = [f for f in reversed(self.frames) if ls[0] in f['t']][0]
            if fr['kind'] == 'm' and all(l in fr['t'] for l in ls): self.goto(ls[0], self.scal(s[1]))
            else:
                for l in ls: self.w('if %s == %s:' % (self.scal(s[1]), l)); self.ind += 1; self.goto(l); self.ind -= 1
        elif k == 'call':
            c, post = self.callcode(s[1], s[2])
            for v, a in post: self.w('%s = ([%s], 0)' % (v, self.e(a)))
            self.w(c)
            for v, a in post: self.assign(a, lambda t: v + '[0][0]')
        elif k == 'return': self.w(self.ret())
        elif k == 'stop': self.rt.add('_stop'); self.w('_stop(%r)' % self.u.name)
        elif k == 'io': self.io(s)
        else: raise SyntaxError(k)
    def ret(self): return 'return ' + self.scal(self.u.name) if self.u.kind == 'F' else 'return'
    def sub(self, b): self.ind += 1; self.block(b) if b else self.w('pass'); self.ind -= 1
    def do(self, s):
        _, v, a, b, st, body, term = s
        tgt = self.scal(v); isint = self.u.typ(v) == 'I'
        f = {'kind': 'for', 't': set(), 'esc': set(), 'body': body}
        sv = 1 if st is None else self.static(st)
        if not isint:
            self.rt.add('_frange'); r = '_frange(%s, %s, %s)' % (self.e(a), self.e(b), '1.0' if st is None else self.e(st))
        elif sv is None: self.rt.add('_drange'); r = '_drange(%s, %s, %s)' % (self.e(a), self.e(b), self.e(st))
        else:
            bb = b
            while bb[0] == 'par': bb = bb[1]
            sg = '-' if sv > 0 else '+'; vb = self.static(bb)
            if vb is not None: hi = str(vb + (1 if sv > 0 else -1))
            elif bb[0] == 'bin' and bb[1] == sg and self.static(bb[3]) == 1: hi = self.e(bb[2])
            else: hi = self.e(bb, 5) + (' + 1' if sv > 0 else ' - 1')
            r = 'range(%s, %s%s)' % (self.e(a), hi, '' if sv == 1 else ', %d' % sv)
        fin = v in self.needfin
        if fin: q = self.t('_r'); self.w('%s = %s' % (q, r)); r = q
        self.w('for %s in %s:' % (tgt, r)); self.ind += 1; self.frames.append(f); self.block(body); self.frames.pop(); self.ind -= 1
        if fin and isint: self.w('else: %s = %s.start + len(%s)*%s.step' % (tgt, q, q, q))
        self.after_loop(f)
    def fmt(self, f):
        if f is None: return 'None'
        if f[0] == 'lab': return "'*'" if f[1] == '*' else repr(self.u.formats[f[1]])
        if f[0] == 'name' and self.u.syms[f[1]].dims is not None: return "''.join(%s)" % self.arr[f[1]][0]
        return self.e(f)
    def wlist(self, items):
        r = []
        for it in items:
            if it[0] == 'ido':
                nm = it[2] + '_i'; old = dict(self.over)
                hi = self.e(('bin', '+', it[4], ('num', '1', 'I'))); lo = self.e(it[3]); st = ', ' + self.e(it[5]) if it[5] else ''
                self.over[it[2]] = (nm, 'I'); inner = self.wlist(it[1]); self.over = old
                r.append('*[_x for %s in range(%s, %s%s) for _x in [%s]]' % (nm, lo, hi, st, inner))
            elif it[0] == 'name' and (s := self.u.syms.get(it[1])) and s.dims is not None and s.param is None:
                b, _, _ = self.arr[it[1]]; o = s.off if s.dummy is None else self.dumoff(it[1])
                r.append('*%s[%s:%s]' % (b, o, self.size(it[1], o)))
            else: r.append(self.e(it))
        return ', '.join(r)
    def size(self, n, o):
        tot = 1
        for lo, hi in self.u.syms[n].dims:
            l, h = self.static(lo), self.static(hi) if hi else None
            if h is None: return ''
            tot *= h-l+1
        return str(o+tot) if isinstance(o, int) else '%s+%d' % (o, tot)
    def rlist(self, items, rd):
        for it in items:
            if it[0] == 'ido':
                hi = self.e(('bin', '+', it[4], ('num', '1', 'I')))
                self.w('for %s in range(%s, %s):' % (self.scal(it[2]), self.e(it[3]), hi)); self.ind += 1; self.rlist(it[1], rd); self.ind -= 1
            elif it[0] == 'name' and self.u.syms[it[1]].dims is not None:
                b, o, _ = self.arr[it[1]]; v = self.t('_i'); s = self.u.syms[it[1]]
                self.w('for %s in range(%s, %s):' % (v, s.off, self.size(it[1], s.off))); self.w('    %s[%s] = %s.next(%r)' % (b, v, rd, self.u.typ(it[1])))
            else: self.assign(it, lambda t: '%s.next(%r)' % (rd, t))
    def io(self, s):
        _, k, kw, items = s; self.rt.add('_io'); un = kw.get('UNIT'); 
        if k == 'WRITE':
            if un[0] != 'lab' and self.ty(un) == 'S':
                self.assign(un, lambda t: '_io.sformat(%s, [%s])' % (self.fmt(kw.get('FMT')), self.wlist(items))); return
            rec = ', rec=' + self.e(kw['REC']) if 'REC' in kw else ''
            self.w('_io.write(%s, %s, [%s]%s)' % ("'*'" if un[0] == 'lab' else self.e(un), self.fmt(kw.get('FMT')), self.wlist(items), rec))
        elif k == 'READ':
            v = self.t('_rd'); rec = ', rec=' + self.e(kw['REC']) if 'REC' in kw else ''
            self.w('%s = _io.read(%s, %s%s)' % (v, "'*'" if un[0] == 'lab' else self.e(un), self.fmt(kw.get('FMT')), rec)); self.rlist(items, v)
        else: self.w('_io.%s(%s)' % (k.lower(), self.e(un)))
    # ------- whole unit
    def analyse(self):
        u = self.u; body = u.body
        # equivalence / common / static storage
        self.R = refs(body); self.assigned = defaultdict(list)
        def walk(lst):
            for l, s in lst:
                if s[0] == 'lassign' and s[1] not in self.assigned[s[2]]: self.assigned[s[2]].append(s[1])
                for b in kids(s): walk(b)
        walk(body)
        for v in self.assigned:
            for l in self.assigned[v]: self.R[l] += 1
        # DO variables whose final value may be used
        self.needfin = set()
        def rd(x, act):
            if isinstance(x, (tuple, list)):
                if len(x) and x[0] == 'name' and len(x) == 2:
                    if x[1] not in act: self.needfin.add(x[1])
                    return
                if len(x) and x[0] == 'ido':
                    rd(x[1], act | {x[2]}); rd(x[3], act); rd(x[4], act); return
                for y in x: rd(y, act)
        def st(lst, act):
            for l, s in lst:
                if s[0] == 'DO':
                    for y in s[2:5]: rd(y, act)
                    st(s[5], act | {s[1]})
                elif s[0] == 'IF':
                    for c, b in s[1]: rd(c, act); st(b, act)
                    if s[2]: st(s[2], act)
                elif s[0] == 'LOOP': st(s[2], act)
                elif s[0] == 'assign':
                    if s[1][0] != 'name': rd(s[1], act)
                    rd(s[2], act)
                elif s[0] == 'io': rd([v for v in s[2].values()], act); rd(s[3], act)
                else: rd(s[1:], act)
        st(body, frozenset())
        for n, sy in u.syms.items():
            if sy.common or sy.dummy is not None: self.needfin.add(n)
        if u.kind == 'F': self.needfin.add(u.name)
    def dimsize(self, n):
        s = self.u.syms[n]; tot = 1
        for lo, hi in s.dims or []:
            l, h = self.static(lo), self.static(hi)
            if l is None or h is None: raise SyntaxError('non constant dims ' + n)
            tot *= h-l+1
        return tot
    def zero(self, t, n=None):
        if t == 'S':
            s = self.u.syms[n]; k = self.static(s.clen) if s.clen is not None else 1; return ' '*(k or 1)
        return {'I': 0, 'R': 0.0, 'D': 0.0, 'C': 0j, 'L': False}[t]
    def layout(self):
        u = self.u; self.arr = {}
        E = {}      # group storage: list name -> values
        def linoff(x):
            if x[0] == 'name': return x[1], 0
            s = u.syms[x[1]]; o = 0; m = 1
            for a, (lo, hi) in zip(x[2], s.dims):
                o += (self.static(a)-self.static(lo))*m
                if hi: m *= self.static(hi)-self.static(lo)+1
            return x[1], o
        # merge equivalence groups
        grp = {}; k = 0
        for g in u.equivs:
            its = [linoff(x) for x in g]; ex = next((n for n, _ in its if n in grp), None)
            if ex is None: k += 1; ex = its[0][0]; grp[ex] = ('EQ%d' % k, 0)
            base = [o for n, o in its if n == ex][0]; nm, off0 = grp[ex]
            for n, o in its:
                if n not in grp: grp[n] = (nm, off0+base-o)
        if grp:
            for nm in {g for g, _ in grp.values()}:
                mn = min(o for g, o in grp.values() if g == nm)
                for n in grp:
                    if grp[n][0] == nm: grp[n] = (nm, grp[n][1]-mn)
        for n, (nm, o) in grp.items(): u.syms[n].store = nm; u.syms[n].off = o; u.syms[n].eq = nm
        for blk, vs in u.commons:
            o = 0
            for n in vs:
                s = u.syms[n]; s.common = blk; s.store = 'C_' + blk; s.off = o; o += self.dimsize(n) if s.dims else 1
            self.rt.add('_common'); self.glob.append('C_%s = _common(%r, %d)' % (blk, blk, o))
        # DATA
        vals = {}
        def init(n): 
            s = u.syms[n]; key = s.store or n
            if key not in vals:
                if s.eq: sz = max(u.syms[m].off + (self.dimsize(m) if u.syms[m].dims else 1) for m in grp if grp[m][0] == key)
                else: sz = self.dimsize(n) if s.dims else 1
                vals[key] = [self.zero(u.typ(n), n)]*sz
            return key
        def targets(items, env):
            for it in items:
                if it[0] == 'ido':
                    lo, hi, st = (self.senv(x, env) if x else 1 for x in it[3:6])
                    for i in range(lo, hi+1, st): yield from targets(it[1], {**env, it[2]: i})
                elif it[0] == 'name':
                    s = u.syms.get(it[1]) or u.sym(it[1])
                    for j in range(self.dimsize(it[1]) if s.dims else 1): yield it[1], j
                else:
                    s = u.syms[it[1]]; o = 0; m = 1
                    for a, (lo, hi) in zip(it[2], s.dims):
                        o += (self.senv(a, env)-self.static(lo))*m
                        if hi: m *= self.static(hi)-self.static(lo)+1
                    yield it[1], o
        for items, vs in u.datas:
            seq = [v for r, v in vs for _ in range(self.static(r))]; tg = list(targets(items, {}))
            if len(seq) < len(tg): raise SyntaxError('DATA count %s %d<%d' % (items, len(seq), len(tg)))
            for (n, o), v in zip(tg, seq):
                key = init(n); s = u.syms[n]; s.static = True; s.data = True; x = self.static(v); t = u.typ(n)
                if t in FL and not isinstance(x, (str, complex)): x = float(x)
                if t == 'S': L = self.static(s.clen) if s.clen is not None else 1; x = x[:L].ljust(L)
                vals[key][(s.off if s.store else 0)+o] = x
        return vals, grp
    def senv(self, x, env):
        if x[0] == 'name' and x[1] in env: return env[x[1]]
        if x[0] == 'bin': return self.static(('bin', x[1], *[('num', str(self.senv(y, env)), 'I') if self.senv(y, env) >= 0 else ('un', '-', ('num', str(-self.senv(y, env)), 'I')) for y in x[2:4]]))
        return self.static(x)
    def listlit(self, v):
        if len(v) > 4 and all(x == v[0] for x in v): return '[%s]*%d' % (self.lit(v[0]), len(v))
        out = []; line = ''
        for x in v:
            c = self.lit(x) + ', '
            if len(line)+len(c) > 105: out.append(line); line = ''
            line += c
        out.append(line.rstrip(', ')); return '[' + '\n    '.join(out) + ']'
    def emit(self):
        u = self.u; vals, grp = self.layout(); self.analyse()
        for blk, vs in u.commons:
            if 'C_'+blk in vals: raise SyntaxError('DATA in COMMON')
        pre = []      # function-body prologue
        params = ['_' + a for a in u.args]
        static = lambda s: s.static or u.save_all
        # storage decisions for scalars
        names = [n for n in u.syms if n not in u.sfuncs]
        plain = defaultdict(list)
        for n in names:
            s = u.syms[n]; t = u.typ(n)
            if s.param is not None or s.ext or s.intr: continue
            if s.dummy is not None:
                if s.used_as_func: continue
                if s.dims is None:
                    if s.modified: s.store, s.off = n + '_', 'o' + n; pre.append('%s_, o%s = _%s' % (n, n, n))
                    else: pre.append('%s = _%s[0][_%s[1]]' % (n, n, n))
                continue
            if s.isfunc or (n == u.name and u.kind == 'F'):
                if s.boxed: s.store, s.off = n + '_', 0; pre.append('%s_ = [%s]' % (n, self.lit(self.zero(t, n))))
                else: pre.append('%s = %s' % (n, self.lit(self.zero(t, n))))
                continue
            if s.common or s.eq: continue
            if s.dims is None:
                if s.used_as_func: continue
                if static(s) and (s.modified or s.boxed):
                    s.store, s.off = n + '_', 0; self.glob.append('%s_ = [%s]' % (n, self.lit(vals.get(n, [self.zero(t, n)])[0])))
                elif s.data: self.glob.append('%s = %s' % (n, self.lit(vals[n][0])))
                elif s.boxed: s.store, s.off = n + '_', 0; pre.append('%s_ = [%s]' % (n, self.lit(self.zero(t, n))))
                elif n in u.reads and s.modified: plain[self.lit(self.zero(t, n))].append(n)
                elif n in u.reads: plain[self.lit(self.zero(t, n))].append(n)
        for z, ns in plain.items():
            for i in range(0, len(ns), 12): pre.append(' = '.join(ns[i:i+12]) + ' = ' + z)
        for g in sorted({g for g, _ in grp.values()}):
            ms = [m for m in grp if grp[m][0] == g]
            if u.syms[ms[0]].common: raise SyntaxError('EQUIVALENCE with COMMON')
            if g not in vals:
                sz = max(u.syms[m].off + (self.dimsize(m) if u.syms[m].dims else 1) for m in ms); vals[g] = [self.zero(u.typ(ms[0]), ms[0])]*sz
            (self.glob if any(static(u.syms[m]) for m in ms) else pre).append('%s = %s' % (g, self.listlit(vals[g])))
        for n in names:
            s = u.syms[n]
            if s.dims is None: continue
            t = u.typ(n)
            if s.dummy is not None:
                st = [1]; off = [] ; cst = 0; o = 'o' + n
                pre.append('%s_, o%s_ = _%s' % (n, n, n))
                codes = []
                for i, (lo, hi) in enumerate(s.dims):
                    m = st[-1]; l = self.static(lo)
                    if l is not None and isinstance(m, int): cst += l*m
                    elif l is not None: cst += 0; off.append(m if l == 1 else '%d*%s' % (l, m)) if l else None
                    else: off.append('(%s)*%s' % (self.e(lo), m))
                    if i < len(s.dims)-1:
                        h = self.static(hi)
                        if h is not None and l is not None and isinstance(m, int): st.append(m*(h-l+1))
                        else:
                            ext = self.e(hi, 6) if l == 1 else '(%s - (%s) + 1)' % (self.e(hi), self.e(lo))
                            v = 's%d%s' % (i+1, n); pre.append('%s = %s' % (v, ext if m == 1 else '%s*%s' % (m, ext))); st.append(v)
                e = 'o%s_' % n + ''.join(' - ' + x for x in off) + (' - %d' % cst if cst > 0 else ' + %d' % -cst if cst < 0 else '')
                pre.append('o%s = %s' % (n, e)); self.arr[n] = (n + '_', 'o' + n, st)
            else:
                st = [1]; cst = 0
                for lo, hi in s.dims:
                    l, h = self.static(lo), self.static(hi); cst += l*st[-1]; st.append(st[-1]*(h-l+1))
                if not s.store:
                    s.store = n; v = vals.get(n) or [self.zero(t, n)]*(st[-1] if self.issrc(u) else st[-1] + 300)
                    (self.glob if static(s) else pre).append('%s = %s' % (n, self.listlit(v)))
                self.arr[n] = (s.store, s.off - cst, st[:-1])
        self.ind = 1
        for n, (a, r) in u.sfuncs.items():
            self.over = {x: (x + '_f', u.typ(x)) for x in a}
            c = self.num(r, u.typ(n)); self.over = {}
            pre.append('def %s(%s): return %s' % (n, ', '.join(x + '_f' for x in a), c))
        # adjustable strides need scalar dummies first: already in order (scalars precede arrays)
        self.block(u.body)
        if u.kind == 'F' and not self.out[-1].strip().startswith('return') or u.kind == 'F' and self.out[-1].startswith('     '): self.w(self.ret())
        if self.used_j: pre.append('_j = 0')
        fn = pyname(u.name)
        imp = sorted(self.imports)
        L = []
        if self.rt: L.append('from .._rt import ' + ', '.join(sorted(self.rt)))
        L += ['from .%s import %s' % (pyname(i), pyname(i)) for i in imp]
        return L, self.glob, 'def %s(%s):' % (fn, ', '.join(params)), ['    ' + p.replace('\n', '\n    ') for p in pre], self.out

# ------------------------------------------------------------------ library-wide analysis
class Lib:
    def __init__(self): self.units = {}
    def add(self, u): self.units[u.name] = u; u.lib = self
    def analyse(self):
        for u in self.units.values(): self.scan(u)
        ch = True
        while ch:
            ch = False
            for u in self.units.values():
                for callee, i, n, whole in u.passes:
                    s = u.syms[n]; cu = None if (cs := u.syms.get(callee)) and cs.dummy is not None else self.units.get(callee)
                    if cu is not None and i < len(cu.args):
                        ds = cu.syms[cu.args[i]]; m = ds.modified
                        if (ds.used_as_func or ds.ext) and not s.used_as_func and s.dummy is not None: s.used_as_func = True; ch = True
                    else: m = True
                    if m and not s.modified: s.modified = True; ch = True
                    if m and not s.boxed: s.boxed = True; ch = True
        for u in self.units.values():
            for s in u.syms.values():
                if s.dummy is None and s.boxed: s.modified = True
    def scan(self, u):
        u.passes = []; u.maybe = set(); em = Emitter(self, u); reads = set(); u.callees = set()
        def ex(x):
            if not isinstance(x, (tuple, list)) or not x: return
            k = x[0]
            if k == 'name' and len(x) == 2: u.sym(x[1]); reads.add(x[1])
            elif k == 'call':
                n = x[1]; s = u.syms.get(n)
                if s and s.dims is not None: reads.add(n); [ex(a) for a in x[2]]
                elif n in u.sfuncs or em.is_intr(n): [ex(a) for a in x[2]]
                else: call(n, x[2])
            elif k in ('num', 'str', 'log', 'lab'): return
            elif k in ('substr',): ex(x[1]); ex(x[2]); ex(x[3])
            elif k == 'ido': u.sym(x[2]); [ex(a) for a in x[1]]; ex(x[3]); ex(x[4]); ex(x[5])
            else:
                for y in x[1:]: ex(y)
        def call(n, args):
            s = u.sym(n)
            if n != u.name: s.used_as_func = True
            u.callees.add(n)
            for i, a in enumerate(args):
                if a[0] == 'name' or a[0] == 'call' and (q := u.syms.get(a[1])) and q.dims is not None:
                    q = u.sym(a[1])
                    if q.param is None and not q.ext and not q.intr: u.passes.append((n, i, a[1], a[0] == 'name'))
                    if a[0] == 'call': [ex(z) for z in a[2]]
                    if q.ext: u.callees.add(a[1])
                    reads.add(a[1])
                else:
                    if a[0] == 'substr': u.passes.append((n, i, a[1][1], False))
                    ex(a)
        def lhs(x):
            if x[0] == 'substr': ex(x[2]); ex(x[3]); lhs(x[1]); reads.add(x[1][1]); return
            if x[0] == 'ido':
                u.sym(x[2]).modified = True; [lhs(a) for a in x[1]]; ex(x[3]); ex(x[4]); return
            u.sym(x[1]).modified = True
            if x[0] == 'call':
                if u.syms[x[1]].dims is None: raise SyntaxError('%s: assignment to undeclared array %s' % (u.name, x[1]))
                [ex(a) for a in x[2]]
        def walk(lst):
            for l, s in lst:
                k = s[0]
                if k == 'assign': lhs(s[1]); ex(s[2])
                elif k == 'IF':
                    for c, b in s[1]: ex(c); walk(b)
                    if s[2]: walk(s[2])
                elif k == 'DO': u.sym(s[1]).modified = True; ex(s[2]); ex(s[3]); ex(s[4]); walk(s[5])
                elif k == 'LOOP': walk(s[2])
                elif k == 'call': call(s[1], s[2])
                elif k == 'cgoto': ex(s[2])
                elif k == 'arith': ex(s[1])
                elif k == 'lassign': u.sym(s[2]).modified = True
                elif k == 'agoto': reads.add(s[1])
                elif k == 'io':
                    if s[1] == 'READ': [lhs(a) for a in s[3]]; [ex(v) for a, v in s[2].items()]
                    else:
                        ex(list(s[2].values()) and ['x'] + list(s[2].values())); [ex(a) for a in s[3]]
                        if s[1] == 'WRITE' and s[2]['UNIT'][0] in ('name', 'substr', 'call') and em.ty(s[2]['UNIT']) == 'S': lhs(s[2]['UNIT'])
        walk(u.body)
        for a, r in u.sfuncs.values(): ex(r)
        for s in u.syms.values():
            for d in s.dims or []: ex(d[0]); ex(d[1]) if d[1] else None
        u.reads = reads
