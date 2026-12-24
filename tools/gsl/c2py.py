"""C to Python translator for the GNU Scientific Library.

The preprocessed C text is parsed with pycparser.  Every C object keeps its C type, so that integer
wrap-around, implicit conversions and pointer arithmetic are reproduced.  Memory model:
  pointer to numbers, to pointers or to gsl_complex -> (list, offset);   pointer to a structure -> the object;
  variable whose address is taken -> one-element list;                    void* from malloc -> _Mem, typed at its first cast.
"""
import ast as pyast, keyword, re, os
from pycparser import c_ast as A

M8, M4 = (1 << 64) - 1, (1 << 32) - 1
D, I, Z, U4, U8, L8, CH = ('n', 'd', 8), ('n', 'i', 4), ('n', 'z', 8), ('n', 'u', 4), ('n', 'u', 8), ('n', 'i', 8), ('n', 'c', 1)
V = ('v',); VP = ('p', V); STR = ('p', CH)
RES = set(keyword.kwlist) | {'range', 'list', 'int', 'float', 'len', 'min', 'max', 'abs', 'type', 'str', 'self', 'bool', 'True', 'False', 'None', 'print', 'gsl', 'dict', 'set', 'id'}
MATH1 = 'sin cos tan asin acos atan sinh cosh tanh asinh acosh atanh exp expm1 log log10 log1p sqrt fabs floor ceil erf erfc rint cbrt log2 exp2 tgamma lgamma trunc'.split()
MATH2 = 'atan2 pow fmod hypot copysign fmax fmin nextafter'.split()
LONG = {'sqrtl': 'sqrt', 'floorl': 'floor', 'fabsl': 'fabs', 'expl': 'exp', 'logl': 'log', 'powl': 'pow', 'fabsf': 'fabs'}
PLAIN = {'fabs': 'abs'}
def pn(n): return n + '_' if n in RES else n

class Bad(Exception): pass
class E:
    __slots__ = 'c t dirty k sp lv alloc'.split()
    def __init__(s, c, t, dirty=False, k=None, sp=None, lv=False, alloc=None): s.c, s.t, s.dirty, s.k, s.sp, s.lv, s.alloc = c, t, dirty, k, sp, lv, alloc
def isn(t): return t[0] == 'n'
def isd(t): return t[0] == 'n' and t[1] == 'd'
def isi(t): return t[0] == 'n' and t[1] != 'd'
def uns(t): return t[0] == 'n' and t[1] in 'zu'
def simple(c): return re.fullmatch(r'[A-Za-z_][\w.]*', c) is not None
def isconst(c): return re.fullmatch(r'-?[\d.]+(e[+-]?\d+)?', c) is not None
def add(a, b):
    if a == '0': return b
    if b == '0': return a
    if a.isdigit() and b.isdigit(): return str(int(a) + int(b))
    return '(%s + %s)' % (a, b)
def mul(a, n): return a if n == 1 else str(int(a)*n) if a.isdigit() else '(%d*%s)' % (n, a)
def fl(v):
    if v != v: return '_nan'
    if v in (float('inf'), float('-inf')): return '_inf' if v > 0 else '(-_inf)'
    return repr(v) if v >= 0 and not (v == 0 and str(v)[0] == '-') else '(%r)' % v

class Unit:
    def __init__(s, path, ast, owner, opts=None):
        s.path, s.ast, s.owner, s.opts = path, ast, owner, opts or {}; s.td = {}; s.st = {}; s.enum = {}; s.gl = {}; s.tagpub = {}; s.need = set(); s.used_struct = set(); s.rt = set(); s.localst = []; s.anon = 0; s.un = set(); s.hoist = []; s.testing = s.opts.get('testing'); s.skipped = []
    # ------------------------------------------------ types
    def typ(s, n):
        k = type(n)
        if k is A.TypeDecl: return s.typ(n.type)
        if k is A.Typename: return s.typ(n.type)
        if k is A.IdentifierType: return s.ident(n.names)
        if k is A.PtrDecl: return ('p', s.typ(n.type))
        if k is A.ArrayDecl:
            d = s.cint(n.dim) if n.dim is not None else None; return ('a', s.typ(n.type), d)
        if k is A.FuncDecl:
            ps = [p for p in (n.args.params if n.args else [])]; va = any(isinstance(p, A.EllipsisParam) for p in ps)
            ts = [s.ptyp(p) for p in ps if not isinstance(p, A.EllipsisParam)]
            if ts == [V]: ts = []
            return ('f', s.typ(n.type), tuple(ts), va)
        if k in (A.Struct, A.Union): return s.struct(n, None)
        if k is A.Enum: s.enums(n); return I
        raise Bad('type ' + k.__name__)
    def ptyp(s, p):
        t = s.typ(p.type if isinstance(p, A.Decl) else p)
        return ('p', t[1]) if t[0] == 'a' else ('p', t) if t[0] == 'f' else t
    def ident(s, names):
        if len(names) == 1:
            n = names[0]
            if n == 'size_t': return Z
            if n in s.td: return s.td[n]
        w = set(names); un = 'unsigned' in w
        if w & {'double', 'float'}: return D
        if 'void' in w: return V
        if 'char' in w: return ('n', 'u', 1) if un else CH
        if 'short' in w: return ('n', 'u' if un else 'i', 2)
        if 'long' in w: return U8 if un else L8
        if w & {'int', 'signed', 'unsigned'}: return U4 if un else I
        if names == ['_Bool']: return I
        raise Bad('unknown type %s' % names)
    def struct(s, n, name):
        nm = n.name or name
        if nm is None: s.anon += 1; nm = '_anon%d' % s.anon
        if n.decls is not None:
            f = []
            for d in n.decls:
                if d.name is None:                                      # anonymous union: its members belong to the outer structure
                    t = s.typ(d.type); f += s.st[t[1]]; continue
                f.append((d.name, s.typ(d.type)))
            s.st[nm] = f; pub = 'gslinc' in str(n.coord) or '/gsl_' in str(n.coord) or str(n.coord).startswith('gsl_')
            s.tagpub[nm] = pub
            if isinstance(n, A.Union): s.un.add(nm)
            if not pub: s.localst.append(nm)
        return ('s', nm)
    def enums(s, n):
        if n.values:
            v = -1
            for e in n.values.enumerators: v = s.cint(e.value) if e.value is not None else v + 1; s.enum[e.name] = v
    def flat(s, t):
        """number of cells when the structure is only an array of numbers (gsl_complex)"""
        if t[0] != 's': return 0
        f = s.st.get(t[1]); return f[0][1][2] if f and len(f) == 1 and f[0][1][0] == 'a' and isn(f[0][1][1]) else 0
    def cells(s, t):
        if t[0] == 'a': return (t[2] or 1)*s.cells(t[1])
        return s.flat(t) or 1
    def cls(s, t): return t[0] == 's' and not s.flat(t)
    def align(s, t):
        if t[0] == 'n': return t[2]
        if t[0] == 'a': return s.align(t[1])
        if t[0] == 's': return max([s.align(x[1]) for x in s.st.get(t[1], [])] + [1])
        return 8
    def size(s, t):
        if t[0] == 'n': return t[2]
        if t[0] in 'pf': return 8
        if t[0] == 'a': return (t[2] or 0)*s.size(t[1])
        if t[0] == 's':
            o = 0
            if t[1] not in s.st: raise Bad('size of incomplete ' + t[1])
            for _, x in s.st[t[1]]: a = s.align(x); o = -(-o//a)*a + s.size(x)
            a = s.align(t); return -(-o//a)*a
        return 1
    def zero(s, t):
        if t[0] == 'n': return '0.0' if t[1] == 'd' else '0'
        if t[0] in 'pfv': return 'None'
        if t[0] == 'a':
            if s.cls(t[1]): return '_sarr([%s() for _ in range(%s)])' % (s.sname(t[1]), t[2])
            b = t[1]
            while b[0] == 'a': b = b[1]
            if s.cls(b): return '_sarr([%s() for _ in range(%d)])' % (s.sname(b), s.cells(t))
            return '[%s]*%d' % (s.zero(b) if not s.flat(b) else '0.0', s.cells(t))
        n = s.flat(t)
        if n: return '[%s]' % ', '.join(['0.0' if isd(s.st[t[1]][0][1][1]) else '0']*n)
        return s.sname(t) + '()'
    def sname(s, t): s.used_struct.add(t[1]); return pn(t[1])
    def cint(s, n):
        e = s.ex(n)
        if e.k is None: raise Bad('constant expected')
        return int(e.k)
    # ------------------------------------------------ conversions
    def clean(s, e): return '(%s & %d)' % (e.c, M8 if e.t[2] == 8 else M4 if e.t[2] == 4 else (1 << 8*e.t[2]) - 1) if e.dirty else e.c
    def isnull(s, e): return e.k == 0 and (isi(e.t) or e.t[0] == 'p')
    def rtf(s, n): s.rt.add(n); return n
    def conv(s, e, t, arg=False, copy=True):
        """code of e converted to type t"""
        if t[0] == 'n':
            if e.t[0] == 'p' or e.t[0] == 'a': raise Bad('pointer used as number')
            if e.t[0] != 'n': raise Bad('cannot convert %s to number' % (e.t,))
            if t[1] == 'd':
                if e.t[1] == 'd': return e.c
                if e.k is not None: return fl(float(e.k))
                return 'float(%s)' % s.clean(e)
            if e.t[1] == 'd':
                if e.k is not None and abs(e.k) < 1e18: return str(int(e.k))
                c = '%s(%s)' % (s.rtf('_int'), e.c)
                return '(%s & %d)' % (c, M8 if t[2] == 8 else M4) if t[1] == 'u' else c
            if e.k is not None:
                v = int(e.k)
                if uns(t): v &= (1 << 8*t[2]) - 1
                elif t[1] == 'i' and uns(e.t): b = 8*t[2]; v = (v + (1 << b - 1) & (1 << b) - 1) - (1 << b - 1)
                return str(v) if v >= 0 else '(%d)' % v
            if uns(t):
                m = (1 << 8*t[2]) - 1
                if uns(e.t):
                    if e.dirty or (e.t[2] > t[2] and e.t[1] != 'z'): return '(%s & %d)' % (e.c, m)
                    return e.c
                if arg and t[1] == 'z' and not re.match(r'^\(?-', e.c): return e.c
                return '(%s & %d)' % (e.c, m)
            if uns(e.t):
                if e.dirty or (e.t[1] == 'u' and e.t[2] >= t[2]): return '%s(%s)' % (s.rtf('_i32' if t[2] == 4 else '_i64'), e.c)
            if t[1] == 'i' and t[2] == 4 and e.t[1] == 'i' and e.t[2] == 8 and s.path.startswith('rng'): return '%s(%s)' % (s.rtf('_i32'), e.c)
            return e.c
        if t[0] == 'p':
            if s.isnull(e): return 'None'
            if e.alloc: return s.alloc(e.alloc, t[1])
            if e.t[0] == 'f': return e.c
            if e.t[0] == 'n': raise Bad('number used as pointer')
            f = e.t[1] if e.t[0] == 'p' else None
            if t[1] == ('s', '_FILE'): return e.c
            if f is not None and t[1][0] != 'v' and t[1][0] != 'f' and (f[0] == 'v' or f[0] == 'n' and f[2] == 1 and not (t[1][0] == 'n' and t[1][2] == 1)):
                if t[1][0] == 'n' and t[1][2] == 1: return e.c
                if s.cls(t[1]): return '%s(%s, %s)' % (s.rtf('_ps'), e.c, s.sname(t[1]))
                b = s.st[t[1][1]][0][1][1] if s.flat(t[1]) else t[1]
                return '%s(%s, %d, %s)' % (s.rtf('_pn'), e.c, s.size(b), s.zero(b))
            if f is not None and s.cls(t[1]) and f[0] == 'n': return '%s(%s, %s)' % (s.rtf('_ps'), e.c, s.sname(t[1]))
            return e.c
        if t[0] == 's':
            if s.flat(t): return 'list(%s)' % e.c if e.lv and copy and simple(e.c) else e.c
            return e.c + '.copy()' if e.lv and copy else e.c
        if t[0] == 'v': return e.c
        return e.c
    def alloc(s, a, t):
        """typed memory: a = (byte-count node, zeroed)"""
        if t[0] == 'v': return '%s(%s)' % (s.rtf('_Mem'), s.conv(s.ex(a[0]), Z))
        n = a[0]; cnt = s.count(n, t)
        if s.cls(t): return s.sname(t) + '()' if cnt == '1' else '%s(%s, %s)' % (s.rtf('_anew'), s.sname(t), cnt)
        if s.flat(t): cnt = mul(cnt, s.flat(t)); z = '0.0'
        else: z = s.zero(t)
        return '([%s]*%s, 0)' % (z, cnt)
    def count(s, n, t):
        """number of elements of type t in a byte count"""
        sz = s.size(t)
        def fac(n):
            if isinstance(n, A.BinaryOp) and n.op == '*': return fac(n.left) + fac(n.right)
            return [n]
        fs = fac(n)
        for i, f in enumerate(fs):
            if isinstance(f, A.Cast): f = f.expr
            if isinstance(f, A.UnaryOp) and f.op == 'sizeof':
                q = s.sizeof(f.expr); r = fs[:i] + fs[i+1:]
                if q % sz == 0:
                    c = '1' if q == sz else str(q//sz)
                    for x in r: x = s.conv(s.ex(x), Z); c = x if c == '1' else '(%s*%s)' % (c, x)
                    return c
        e = s.ex(n)
        if e.k is not None: return str(max(int(e.k)//sz, 1))
        return '(%s//%d)' % (s.conv(e, Z), sz)
    def sizeof(s, n):
        if isinstance(n, A.Typename): return s.size(s.typ(n))
        o = s.rt.copy(); e = s.etype(n); s.rt = o; return s.size(e)
    def etype(s, n):
        l = s.loc(n)
        return l[-1] if l else s.ex(n).t
    # ------------------------------------------------ locations
    def var(s, n):
        for sc in reversed(s.sc):
            if n in sc: return sc[n]
        return None
    def loc(s, n):
        """('V', name, type) | ('B', buffer, offset, type) | ('A', object, field, type) | ('O', object, type) | None"""
        k = type(n)
        if k is A.ID:
            v = s.var(n.name) if s.sc else None
            if v: nm, t, boxed = v
            elif n.name in s.gl:
                t = s.gl[n.name]; boxed = False; nm = s.gname(n.name)
                if t[0] == 'f': return None
            else: return None
            if t[0] == 'a' or s.flat(t) or boxed: return ('B', nm, '0', t)
            return ('O', nm, t) if t[0] == 's' else ('V', nm, t)
        if k is A.ArrayRef:
            b = s.ex(n.name); i = s.ex(n.subscript)
            if b.t[0] != 'p': b, i = i, b
            return s.at(b, s.idx(i))
        if k is A.UnaryOp and n.op == '*':
            b = s.ex(n.expr)
            if b.t[0] == 'f' or b.t[0] == 'p' and b.t[1][0] == 'f': return None
            return s.at(b, '0')
        if k is A.StructRef:
            if n.type == '->':
                b = s.ex(n.name)
                if b.t[0] != 'p': raise Bad('-> on ' + str(b.t))
                st = b.t[1]
                if s.flat(st): bf, of = s.split(b); return ('B', bf, of, s.st[st[1]][0][1])
                o = b.c
            else:
                l = s.loc(n.name)
                if l is None: e = s.ex(n.name); st = e.t; l = ('B', e.c, '0', st) if s.flat(st) else ('O', e.c, st)
                st = l[-1]
                if s.flat(st): return ('B', l[1], l[2], s.st[st[1]][0][1])
                o = s.val(l).c
            t = dict(s.st[st[1]])[n.field.name]; f = pn(n.field.name)
            if not simple(o): o = '(%s)' % o
            if st[1] in s.un and t[0] == 'p' and t[1][0] == 'n': return ('U', '%s(%s.work_void, %d, %s)' % (s.rtf('_un'), o, s.size(t[1]), s.zero(t[1])), t)
            if t[0] == 'a' or s.flat(t): return ('B', o + '.' + f, '0', t)
            return ('O', o + '.' + f, t) if t[0] == 's' else ('A', o, f, t)
        if k is A.Cast:
            return None
        return None
    def idx(s, i):
        if i.k is not None: return str(int(i.k))
        return i.c if not isd(i.t) else '%s(%s)' % (s.rtf('_int'), i.c)
    def offs(s, p):
        return p.sp[1] if p.sp and ':=' not in p.sp[0] else s.split(p)[1] if simple(p.c) else '(%s)[1]' % p.c
    def split(s, p):
        if p.sp: return p.sp
        if simple(p.c):
            if p.c in s.sp: return s.sp[p.c]
            return p.c + '[0]', p.c + '[1]'
        s.tmp += 1; t = '_t%d' % s.tmp; return '(%s := %s)[0]' % (t, p.c), t + '[1]'
    def at(s, p, i):
        t = p.t[1]
        if t[0] == 'v': raise Bad('dereference of void*')
        if s.cls(t):
            if p.sp: return ('O', '%s[%s]' % (p.sp[0], add(p.sp[1], i)), t)
            return ('O', p.c if i == '0' else '%s(%s, %s)' % (s.rtf('_padd'), p.c, i), t)
        b, o = s.split(p); return ('B', b, add(o, mul(i, s.cells(t))), t)
    def val(s, l):
        t = l[-1]
        if l[0] == 'V': return E(l[1], t, lv=True)
        if l[0] == 'U': return E(l[1], t)
        if l[0] == 'A': return E(l[1] + '.' + l[2], t, lv=True)
        if l[0] == 'O': return E(l[1], t, lv=True)
        b, o = l[1], l[2]
        if t[0] == 'a':
            if s.cls(t[1]): return E('%s[%s]' % (b, o), ('p', t[1]), sp=(b, o))
            return E('(%s, %s)' % (b, o), ('p', t[1]), sp=(b, o))
        n = s.flat(t)
        if n: return E(b, t, lv=True) if o == '0' and simple(b) and not b.endswith('_b') else E('%s[%s:%s]' % (b, o, add(o, str(n))), t)
        return E('%s[%s]' % (b, o), t, lv=True)
    def addr(s, l):
        t = l[-1]
        if l[0] == 'B':
            if t[0] == 'a': return E('(%s, %s)' % (l[1], l[2]), ('p', t), sp=(l[1], l[2]))
            return E('(%s, %s)' % (l[1], l[2]), ('p', t), sp=(l[1], l[2]))
        if l[0] == 'O': return E(l[1], ('p', t))
        if l[0] == 'A': return E('(%s(%s, %r), 0)' % (s.rtf('_Field'), l[1], l[2]), ('p', t))
        s.ref.add(l[1]); 
        if l[1] in s.gl: return E('(%s(%s, %r), 0)' % (s.rtf('_Glob'), 'globals()', l[1]), ('p', t))
        raise Bad('address of unboxed ' + l[1])
    def gname(s, n):
        o = s.owner.get(n)
        if n in s.defd or o is None: return s.hn.get(n, pn(n))
        if n in s.opts.get('mutable', ()): s.need.add('@' + n); return '_%s.%s' % (os.path.basename(o)[:-2], pn(n))
        s.need.add(n); return pn(n)
    # ------------------------------------------------ expressions
    def ex(s, n):
        k = type(n).__name__; f = getattr(s, 'x_' + k, None)
        if f is None: raise Bad('expression ' + k)
        return f(n)
    def x_Constant(s, n):
        v, t = n.value, n.type
        if t == 'string': return E(repr(pyast.literal_eval(s.cstr(v))), STR)
        if t == 'char': return E(str(ord(pyast.literal_eval(v))), I, k=ord(pyast.literal_eval(v)))
        if t in ('double', 'float', 'long double'):
            x = v.rstrip('fFlL'); x = float.fromhex(x) if x[:2] in ('0x', '0X') else float(x); return E(fl(x), D, k=x)
        w = v.lower(); suf = w[len(w.rstrip('ul')):]; w = w.rstrip('ul'); x = int(w, 16) if w[:2] == '0x' else int(w, 8) if len(w) > 1 and w[0] == '0' else int(w)
        u = 'u' in suf; l = 'l' in suf; hexo = w[0] == '0' and len(w) > 1
        if l or x > (M4 if u or hexo else M4 >> 1): t = U8 if u or x > M8 >> 1 else L8
        else: t = U4 if u or x > M4 >> 1 else I
        return E(str(x), t, k=x)
    def cstr(s, v): return re.sub(r'\\([0-7]{1,3})', lambda m: '\\x%02x' % int(m.group(1), 8), v)
    def x_ID(s, n):
        if s.sc is None or not s.var(n.name):
            if n.name in s.enum: return E(str(s.enum[n.name]) if s.enum[n.name] >= 0 else '(%d)' % s.enum[n.name], I, k=s.enum[n.name])
            if n.name in ('stdout', 'stderr', 'stdin'): return E(repr(n.name), VP)
            if n.name in s.gl and s.gl[n.name][0] == 'f': return E(s.gname(n.name), s.gl[n.name])
        l = s.loc(n)
        if l is None: raise Bad('unknown name ' + n.name)
        return s.val(l)
    def x_ArrayRef(s, n): return s.val(s.loc(n))
    def x_StructRef(s, n): return s.val(s.loc(n))
    def x_Cast(s, n):
        t = s.typ(n.to_type)
        if isinstance(n.expr, A.InitList): return E(s.init(t, n.expr), t)
        e = s.ex(n.expr)
        if t[0] == 'v': return e
        if t[0] == 'p' and s.isnull(e): return E('None', t, k=0)
        if t[0] == 'p':
            if e.alloc and t[1] == V: return e
            if t[1][0] == 'n' and t[1][2] == 1 and e.t[0] == 'p' and not (e.t[1][0] == 'n' and e.t[1][2] == 1): return E(e.c, t, sp=e.sp)
            c = s.conv(e, t); return E(c, t, sp=e.sp if c == e.c else None)
        if t[0] == 'n':
            if e.t[0] == 'p': raise Bad('pointer to integer cast')
            if e.k is not None:
                if isd(t): return E(fl(float(e.k)), D, k=float(e.k))
                c = s.conv(e, t); v = int(c.strip('()')); return E(c, t, k=v)
            if isd(t) and isd(e.t): return E(e.c, t)
            return E(s.conv(e, t), t)
        return e
    def arith(s, a, b):
        """usual arithmetic conversions"""
        x, y = a.t, b.t
        if isd(x) or isd(y): return D
        p = lambda t: I if t[2] < 4 else t
        x, y = p(x), p(y)
        if x == y: return x
        if uns(x) == uns(y): return x if x[2] > y[2] or x[2] == y[2] and x[1] == 'z' else y
        u, i = (x, y) if uns(x) else (y, x)
        return u if u[2] >= i[2] else i
    def opd(s, e, t):
        """operand for arithmetic in type t"""
        if isd(t): return s.conv(e, D) if e.k is not None else s.clean(e)
        return e.c
    def x_BinaryOp(s, n):
        op = n.op
        if op in ('&&', '||'):
            a, b = s.cond(n.left), s.cond(n.right); return E('(1 if %s %s %s else 0)' % (a, 'and' if op == '&&' else 'or', b), I)
        a, b = s.ex(n.left), s.ex(n.right)
        pa, pb = a.t[0] in 'pf', b.t[0] in 'pf'
        if op in ('==', '!=', '<', '>', '<=', '>='):
            if pa or pb:
                if op in ('==', '!='):
                    neg = op == '!='
                    if s.isnull(a): a, b = b, a
                    if s.isnull(b): return E('(%s is %sNone)' % (a.c, 'not ' if neg else ''), I)
                    if a.t[0] == 'f' or a.t[1][0] == 'f' or (a.t[0] == 'p' and s.cls(a.t[1])): return E('(%s is %s%s)' % (a.c, 'not ' if neg else '', b.c), I)
                    return E('(%s%s(%s, %s))' % ('not ' if neg else '', s.rtf('_peq'), a.c, b.c), I)
                return E('(%s %s %s)' % (s.offs(a), op, s.offs(b)), I)
            t = s.arith(a, b)
            if a.k is not None and b.k is not None: v = int(eval('a %s b' % op, {'a': a.k, 'b': b.k})); return E(str(v), I, k=v)
            c = lambda e: s.conv(e, D) if isd(t) and e.k is not None else s.clean(e) if isd(t) else s.conv(e, t)
            return E('(%s %s %s)' % (c(a), op, c(b)), I)
        if pa or pb:
            if op == '-' and pa and pb:
                if s.cls(a.t[1]): return E('%s(%s, %s)' % (s.rtf('_pdiff'), a.c, b.c), L8)
                q = s.cells(a.t[1]); c = '(%s - %s)' % (s.offs(a), s.offs(b)); return E(c if q == 1 else '(%s//%d)' % (c, q), L8)
            if pb: a, b = b, a
            return s.padd(a, b, op)
        t = s.arith(a, b)
        if op in ('<<', '>>'): t = a.t if a.t[2] >= 4 else I
        if a.k is not None and b.k is not None:
            v = s.fold(op, a.k, b.k, t)
            if v is not None: return E(fl(v) if isd(t) else str(v) if v >= 0 else '(%d)' % v, t, k=v)
        if isd(t):
            x, y = s.opd(a, t), s.opd(b, t)
            if op == '/': return E(s.div(x, y, b.k), D)
            return E('(%s %s %s)' % (x, op, y), D)
        if op in '+-*':
            d = uns(t) and (op == '-' or a.dirty or b.dirty or t[1] == 'u' or (not uns(a.t) and a.k is None) or (not uns(b.t) and b.k is None))
            if op == '*' and (a.k == 1 or b.k == 1): e = b if a.k == 1 else a; return E(e.c, t, d or e.dirty)
            return E('(%s %s %s)' % (a.c, op, b.c), t, d)
        x, y = s.conv(a, t), s.conv(b, t) if op not in ('<<', '>>') else s.clean(b)
        if op in ('/', '%'):
            if uns(t): return E('(%s %s %s)' % (x, '//' if op == '/' else '%', y), t)
            return E('%s(%s, %s)' % (s.rtf('_idiv' if op == '/' else '_imod'), x, y), t)
        if op == '<<': return E('(%s << %s)' % (x, y), t, uns(t))
        return E('(%s %s %s)' % (x, op, y), t)
    def fold(s, op, a, b, t):
        try:
            if op == '/': v = a/b if isd(t) else int(a)//int(b) if uns(t) or (a >= 0) == (b > 0) else -(-int(a)//int(b)) if a < 0 else -(int(a)//-int(b))
            elif op == '%': v = int(a) % int(b) if a >= 0 and b > 0 else None
            else: v = eval('a %s b' % op, {'a': float(a) if isd(t) else int(a), 'b': float(b) if isd(t) else int(b)})
            if v is not None and uns(t): v &= (1 << 8*t[2]) - 1
            return v
        except (ZeroDivisionError, OverflowError): return None
    def div(s, x, y, k):
        if k: return '(%s / %s)' % (x, y)
        if simple(y) or re.fullmatch(r'[\w.]+\[[\w.]+\]', y): return '(%s / %s if %s else %s(%s, %s))' % (x, y, y, s.rtf('_fdiv'), x, y)
        return '%s(%s, %s)' % (s.rtf('_fdiv'), x, y)
    def padd(s, p, i, op):
        t = p.t[1]
        if t[0] == 'v' or t[0] == 'n' and t[2] == 1: return E('%s(%s, %s%s)' % (s.rtf('_cptr'), p.c, '-' if op == '-' else '', s.idx(i)), p.t)
        ix = s.idx(i)
        if op == '-': ix = '(-%s)' % ix
        if s.cls(t):
            if p.sp: o = add(p.sp[1], ix); return E('%s[%s]' % (p.sp[0], o), p.t, sp=(p.sp[0], o))
            return E('%s(%s, %s)' % (s.rtf('_padd'), p.c, ix), p.t)
        b, o = s.split(p); o = add(o, ix if op == '-' and s.cells(t) == 1 else mul(ix, s.cells(t))); return E('(%s, %s)' % (b, o), p.t, sp=(b, o) if ':=' not in b else None)
    def x_UnaryOp(s, n):
        op = n.op
        if op == 'sizeof': v = s.sizeof(n.expr); return E(str(v), Z, k=v)
        if op == '&':
            if isinstance(n.expr, A.UnaryOp) and n.expr.op == '*': return s.ex(n.expr.expr)
            l = s.loc(n.expr)
            if l is None:
                e = s.ex(n.expr)
                if e.t[0] == 'f': return e
                raise Bad('address of expression')
            return s.addr(l)
        if op == '*':
            l = s.loc(n)
            if l is None: return s.ex(n.expr)
            return s.val(l)
        if op == '!': return E('(0 if %s else 1)' % s.cond(n.expr), I)
        if op in ('++', '--', 'p++', 'p--'): return s.incr(n)
        e = s.ex(n.expr)
        if e.k is not None:
            v = -e.k if op == '-' else e.k if op == '+' else ~int(e.k); t = e.t if isd(e.t) or e.t[2] >= 4 else I
            if uns(t): v &= (1 << 8*t[2]) - 1
            return E(fl(v) if isd(t) else str(v) if v >= 0 else '(%d)' % v, t, k=v)
        if op == '+': return e
        t = e.t if isd(e.t) or e.t[2] >= 4 else I
        if op == '-': return E('(-%s)' % e.c, t, uns(t))
        if op == '~': return E('(~%s)' % e.c, t, uns(t))
        raise Bad('unary ' + op)
    def incr(s, n):
        l = s.loc(n.expr); t = l[-1]; d = 1 if '++' in n.op else -1; post = n.op[0] == 'p'; sg = '+' if d > 0 else '-'
        if t[0] == 'p':
            if l[0] != 'V' or s.cls(t[1]): raise Bad('pointer increment')
            q = s.cells(t[1]); s.tmp += 1; tt = '_t%d' % s.tmp
            return E('((%s := %s), (%s := (%s[0], %s[1] %s %d)))[%d]' % (tt, l[1], l[1], tt, tt, sg, q, 0 if post else 1), t)
        if l[0] == 'V':
            nw = '%s %s 1' % (l[1], sg)
            if uns(t) and (d < 0 or t[1] == 'u'): m = (1 << 8*t[2]) - 1; c = '(%s := (%s) & %d)' % (l[1], nw, m); return E('((%s %s 1) & %d)' % (c, '-' if d > 0 else '+', m) if post else c, t)
            c = '(%s := %s)' % (l[1], nw); return E('(%s %s 1)' % (c, '-' if d > 0 else '+') if post else c, t)
        if l[0] == 'B': return E('%s(%s, %s, %d, %d)' % (s.rtf('_binc'), l[1], l[2], d, post), t, uns(t) and d < 0)
        return E('%s(%s, %r, %d, %d)' % (s.rtf('_ainc'), l[1], l[2], d, post), t, uns(t) and d < 0)
    def x_TernaryOp(s, n):
        a, b = s.ex(n.iftrue), s.ex(n.iffalse); c = s.cond(n.cond)
        if a.t[0] == 'n' and b.t[0] == 'n': t = s.arith(a, b)
        else: t = b.t if s.isnull(a) and b.t[0] != 'n' else a.t
        if c in ('True', 'False'): return a if c == 'True' else b
        return E('(%s if %s else %s)' % (s.conv(a, t), c, s.conv(b, t)), t)
    def x_ExprList(s, n):
        es = [s.ex(x) for x in n.exprs]; return E('(%s)[-1]' % ', '.join(s.clean(e) if e.t[0] == 'n' else e.c for e in es), es[-1].t)
    def x_Assignment(s, n):
        l = s.loc(n.lvalue); t = l[-1]; c = s.rhs(n, l)
        if l[0] == 'V': return E('(%s := %s)' % (l[1], c), t)
        if l[0] == 'A': return E('%s(%s, %r, %s)' % (s.rtf('_seta'), l[1], l[2], c), t)
        if l[0] == 'B' and not s.flat(t): return E('%s(%s, %s, %s)' % (s.rtf('_setb'), l[1], l[2], c), t)
        raise Bad('structure assignment inside an expression')
    def rhs(s, n, l):
        t = l[-1]
        if n.op == '=': return s.conv(s.ex(n.rvalue), t)
        a = s.val(l); a.lv = False
        if ':=' in a.c: raise Bad('side effect in compound assignment')
        b = s.ex(n.rvalue); op = n.op[:-1]; x = s.bin2(op, a, b); return s.conv(x, t)
    def bin2(s, op, a, b):
        s._ab = (a, b); o = s.ex; seq = iter((a, b)); s.ex = lambda n: next(seq)
        try: return s.x_BinaryOp(A.BinaryOp(op, None, None))
        finally: del s.ex
    def cond(s, n):
        if isinstance(n, A.BinaryOp) and n.op in ('&&', '||'): return '(%s %s %s)' % (s.cond(n.left), 'and' if n.op == '&&' else 'or', s.cond(n.right))
        if isinstance(n, A.UnaryOp) and n.op == '!': return '(not %s)' % s.cond(n.expr)
        e = s.ex(n)
        if e.k is not None: return 'True' if e.k else 'False'
        if e.t[0] in 'pf': return '(%s is not None)' % e.c
        return s.clean(e)
    # ------------------------------------------------ calls
    def x_FuncCall(s, n):
        args = n.args.exprs if n.args else []; fn = n.name
        while isinstance(fn, A.UnaryOp) and fn.op == '*': fn = fn.expr
        if isinstance(fn, A.ID) and not (s.sc and s.var(fn.name)):
            f = fn.name; r = s.builtin(f, args)
            if r is not None: return r
        fe = s.ex(fn); t = fe.t
        if t[0] == 'p': t = t[1]
        if t[0] != 'f': raise Bad('call of ' + str(t))
        out = []
        for i, a in enumerate(args):
            e = s.ex(a)
            if i < len(t[2]): out.append(s.conv(e, t[2][i], arg=True, copy=False))
            else: out.append(s.clean(e) if e.t[0] == 'n' else e.c)
        c = fe.c if simple(fe.c) else '(%s)' % fe.c
        if s.testing is None and isinstance(fn, A.ID) and fn.name in ('gsl_vector_get', 'gsl_vector_int_get', 'gsl_matrix_get', 'gsl_permutation_get') and simple(out[0]) and s.inl:
            o = out[0]
            if fn.name == 'gsl_permutation_get': return E('%s.data[0][%s]' % (o, add(o + '.data[1]', out[1])), Z)
            if fn.name == 'gsl_matrix_get': return E('%s.data[0][%s.data[1] + %s*%s.tda + %s]' % (o, o, out[1], o, out[2]), D)
            return E('%s.data[0][%s.data[1] + %s*%s.stride]' % (o, o, out[1], o), t[1])
        return E('%s(%s)' % (c, ', '.join(out)), t[1])
    def builtin(s, f, a):
        f = LONG.get(f, f); d = lambda i: s.conv(s.ex(a[i]), D)
        if f in MATH1: return E('%s(%s)' % (PLAIN.get(f) or s.rtf('_' + f), d(0)), D)
        if f in MATH2: return E('%s(%s, %s)' % (s.rtf('_' + f), d(0), d(1)), D)
        if f in ('abs', 'labs'): return E('abs(%s)' % s.conv(s.ex(a[0]), L8 if f == 'labs' else I), I)
        if f in ('isnan', 'isinf', 'isfinite', 'finite'): return E('%s(%s)' % (s.rtf('_' + f), d(0)), I)
        if f == 'signbit': return E('(1 if %s(1.0, %s) < 0 else 0)' % (s.rtf('_copysign'), d(0)), I)
        if f == '__builtin_inf_': return E(s.rtf('_inf'), D)
        if f == '__builtin_nan_': return E(s.rtf('_nan'), D)
        if f in ('frexp', 'modf', 'frexpl', 'lgamma_r'): return E('%s(%s, %s)' % (s.rtf('_' + f.replace('expl', 'exp')), d(0), s.ex(a[1]).c), D)
        if f in ('ldexp', 'ldexpl'): return E('%s(%s, %s)' % (s.rtf('_ldexp'), d(0), s.conv(s.ex(a[1]), I)), D)
        if f == 'fma': return E('%s(%s, %s, %s)' % (s.rtf('_fma'), d(0), d(1), d(2)), D)
        if f == 'malloc': return E('%s(%s)' % (s.rtf('_Mem'), s.conv(s.ex(a[0]), Z)), VP, alloc=(a[0], 0))
        if f == 'calloc':
            n = A.BinaryOp('*', a[0], a[1]); return E('%s(%s)' % (s.rtf('_Mem'), s.conv(s.ex(n), Z)), VP, alloc=(n, 1))
        if f == 'free': return E('None', V)
        if f == 'realloc':
            p = s.ex(a[0]); t = s.strip(a[0]); return E('%s(%s, %s, %s)' % (s.rtf('_realloc'), p.c, s.count(a[1], t), s.zero(t)), ('p', t))
        if f in ('memcpy', 'memmove'):
            t, u = s.strip(a[0]), s.strip(a[1])
            if t[0] == 'v': t = u
            x, y = s.unc(a[0]), s.unc(a[1])
            if t[0] == 'v' or t[0] == 'n' and t[2] == 1: return E('%s(%s, %s, %s)' % (s.rtf('_vcpy'), x.c, y.c, s.conv(s.ex(a[2]), Z)), VP)
            c = s.count(a[2], t)
            if s.cls(t):
                if c == '1': return E('%s._set(%s)' % (x.c, y.c), VP)
                return E('%s(%s, %s, %s)' % (s.rtf('_scpy'), x.c, y.c, c), VP)
            return E('%s(%s, %s, %s)' % (s.rtf('_cpy'), x.c, y.c, mul(c, s.cells(t))), VP)
        if f == 'memset':
            t = s.strip(a[0]); x = s.unc(a[0]); 
            if t[0] == 'v': return E('%s(%s)' % (s.rtf('_vzero'), x.c), VP)
            c = s.count(a[2], t)
            if s.cls(t): return E('%s._zero()' % x.c, VP)
            if t[0] == 'n' and t[2] == 1: return E('%s(%s, %s, %s)' % (s.rtf('_fill'), x.c, c, s.ex(a[1]).c), VP)
            return E('%s(%s, %s, %s)' % (s.rtf('_fill'), x.c, mul(c, s.cells(t)), '0.0' if s.flat(t) else s.zero(t)), VP)
        if f in ('printf', 'puts', 'fprintf', 'sprintf', 'fflush', 'putchar', 'snprintf', 'fputs', 'fputc', 'putc'):
            r = [];
            for x in a: e = s.ex(x); r.append(s.clean(e) if e.t[0] == 'n' else e.c)
            return E('%s(%s)' % (s.rtf('_' + f), ', '.join(r)), I)
        if f in ('exit', 'abort'): return E('%s(%s)' % (s.rtf('_' + f), ', '.join(s.ex(x).c for x in a)), V)
        if f in ('strcmp', 'strlen', 'strcpy', 'strcat', 'getenv', 'atoi', 'strncmp'): return E('%s(%s)' % (s.rtf('_' + f), ', '.join(s.ex(x).c for x in a)), {'strcmp': I, 'strncmp': I, 'strlen': Z, 'atoi': I}.get(f, STR))
        if f == 'qsort': return E('%s(%s, %s, %s, %s)' % (s.rtf('_qsort'), s.unc(a[0]).c, s.conv(s.ex(a[1]), Z), s.sizeof2(a), s.ex(a[3]).c), V)
        if f in ('rand', 'srand'): return E('%s(%s)' % (s.rtf('_' + f), ', '.join(s.ex(x).c for x in a)), I)
        if f == 'time': return E('0', L8)
        if f == 'gsl_error': e = s.ex(a[0]); s.need.add('gsl_error'); return E('gsl_error(%s, %s)' % (e.c, s.ex(a[3]).c), V)
        if f in ('gsl_vector_alloc_', ): return None
        return None
    def sizeof2(s, a): return str(s.cells(s.strip(a[0])))
    def strip(s, n):
        while isinstance(n, A.Cast): n = n.expr
        t = s.ex(n).t; return t[1] if t[0] == 'p' else t
    def unc(s, n):
        while isinstance(n, A.Cast): n = n.expr
        return s.ex(n)
    # ------------------------------------------------ initialisers
    def init(s, t, n):
        """storage of an object of type t"""
        if t[0] == 'a':
            if isinstance(n, A.Constant) and n.type == 'string': return '[%s] + [0]*%d' % (s.ex(n).c, max(s.cells(t) - 1, 0))
            if not isinstance(n, A.InitList): raise Bad('array initialiser')
            b = t[1]; items = []; pos = 0; want = t[2]
            if b[0] in 'as' and s.cells(b) >= 1 and n.exprs and not any(isinstance(x, (A.InitList, A.NamedInitializer)) for x in n.exprs) and (b[0] == 'a'):
                w = s.cells(b); g = [A.InitList(n.exprs[i:i+w]) for i in range(0, len(n.exprs), w)]; n = A.InitList(g)
            el = {}
            for x in n.exprs:
                if isinstance(x, A.NamedInitializer): pos = s.cint(x.name[0]); x = x.expr
                el[pos] = s.init(b, x); pos += 1
            N = want if want is not None else (max(el) + 1 if el else 0)
            if s.cls(b): return '_sarr([%s])' % ', '.join(el.get(i) or s.zero(b) for i in range(N)) if s.rtf('_sarr') else ''
            if b[0] == 'a' or s.flat(b):
                c = []; z = s.zero(b); w = s.cells(b)
                for i in range(N):
                    q = el.get(i, z); m = re.fullmatch(r'\[(.*)\]\*(\d+)', q, re.S)
                    if m: q = '[%s]' % ', '.join([m.group(1)]*int(m.group(2)))
                    m = re.fullmatch(r'(\[.*\]) \+ \[([^\]]*)\]\*(\d+)', q, re.S)
                    if m: q = m.group(1)[:-1] + ''.join(', ' + m.group(2) for _ in range(int(m.group(3)))) + ']'
                    if not (q[0] == '[' and q[-1] == ']'): q = '[*%s]' % q
                    c.append(q[1:-1])
                return '[%s]' % ', '.join(c)
            m = max(el) + 1 if el else 0; z = s.zero(b); c = '[%s]' % ', '.join(el.get(i, z) for i in range(m))
            return c if N <= m else '%s + [%s]*%d' % (c, z, N - m) if m else '[%s]*%d' % (z, N)
        if t[0] == 's' and isinstance(n, A.InitList):
            f = s.st[t[1]]
            if s.flat(t): return s.init(f[0][1], n.exprs[0] if n.exprs and isinstance(n.exprs[0], A.InitList) else n)
            v = {}; pos = 0; ex = list(n.exprs)
            while ex:
                x = ex.pop(0)
                if isinstance(x, A.NamedInitializer): pos = [q[0] for q in f].index(x.name[0].name); x = x.expr
                ft = f[pos][1]
                if ft[0] == 'a' and not isinstance(x, A.InitList) and not (isinstance(x, A.Constant) and x.type == 'string'): g = [x] + [ex.pop(0) for _ in range(min(s.cells(ft) - 1, len(ex)))]; x = A.InitList(g)
                v[pos] = s.init(ft, x); pos += 1
            m = max(v) + 1 if v else 0; return '%s(%s)' % (s.sname(t), ', '.join(v.get(i) or s.zero(f[i][1]) for i in range(m)))
        if isinstance(n, A.InitList): return s.init(t, n.exprs[0]) if n.exprs else s.zero(t)
        return s.conv(s.ex(n), t)
    # ------------------------------------------------ statements
    def ind(s, L): return ['    ' + x for x in L] or ['    pass']
    def block(s, n, scope=True):
        if n is None: return []
        if not isinstance(n, A.Compound): return s.stmt(n)
        s.sc.append({}); r = s.seq(n.block_items or []); s.sc.pop(); return r
    def seq(s, items):
        # labels of this block: resumable sequence of segments
        labs = [(i, x) for i, x in enumerate(items) if isinstance(x, A.Label) and x.name in s.gotos]
        if not labs:
            r = []
            for x in items:
                if isinstance(x, A.Label): r += s.stmt(x.stmt); continue
                r += s.stmt(x)
            return r
        out = []; pre = [x for x in items if isinstance(x, A.Decl)]
        segs = []; cur = []
        for x in items:
            if isinstance(x, A.Label) and x.name in s.gotos: segs.append(cur); s.lab[x.name] = len(segs); cur = [x.stmt]
            elif isinstance(x, A.Label): cur.append(x.stmt)
            else: cur.append(x)
        segs.append(cur); s.pcn += 1; pc = '_pc%d' % s.pcn; brk = s.loopdepth_break(items); out.append(pc + ' = 0')
        s.loops.append(['L', pc, False, False]); body = []
        for i, g in enumerate(segs):
            b = []
            for x in g: b += s.stmt(x)
            if i == 0: body += ['if %s == 0:' % pc] + s.ind(b)
            else: body += ['if %s <= %d:' % (pc, i)] + s.ind(b)
        lp = s.loops.pop(); w = ['while True:', '    try:'] + s.ind(s.ind(body + ['break']))
        for _, x in labs: w += ['    except _Goto_%s:' % x.name, '        %s = %d' % (pc, s.lab[x.name])]; s.gdefs.add(x.name)
        out += w
        if lp[2]: out = [pc + 'b = False'] + out + ['if %sb:' % pc, '    break']
        if lp[3]: out = [pc + 'c = False'] + out + ['if %sc:' % pc] + s.ind(s.do_continue())
        return out
    def loopdepth_break(s, items): return None
    def stmt(s, n):
        if n is None: return []
        k = type(n).__name__; f = getattr(s, 's_' + k, None)
        if f: return f(n)
        e = s.ex(n)                                                      # expression statement
        return [] if e.c == 'None' or simple(e.c) or e.k is not None else [e.c]
    def s_EmptyStatement(s, n): return []
    def s_Compound(s, n): return s.block(n)
    def s_DeclList(s, n): return [x for d in n.decls for x in s.s_Decl(d)]
    def s_Typedef(s, n): s.typedef(n); return []
    def s_Pragma(s, n): return []
    def uniq(s, n, t, boxed):
        p = pn(n); o = s.names.get(p); key = (t, boxed); q = p; i = 1
        live = {v[0] for sc in s.sc for v in sc.values()}
        while q in live or (q in s.names and s.names[q] != key) or q in s.refd: q = '%s_%d' % (p, i); i += 1
        s.names[q] = key; return q
    def s_Decl(s, d):
        if d.name is None: s.typ(d.type); return []
        if isinstance(d.type, A.FuncDecl): s.gl.setdefault(d.name, s.typ(d.type)); return []
        t = s.typ(d.type)
        if t[0] == 'a' and t[2] is None:
            if isinstance(d.init, A.InitList): 
                n = len(d.init.exprs)
                if t[1][0] == 'a' and not isinstance(d.init.exprs[0], A.InitList): n = n//s.cells(t[1])
                t = ('a', t[1], n)
            elif d.init is not None: t = ('a', t[1], len(d.init.value))
        if 'extern' in (d.storage or []): return []
        const = 'const' in (d.quals or []) or 'const' in s.quals(d.type)
        if 'static' in (d.storage or []) or (const and t[0] == 'a' and d.init is not None and s.allconst(d.init)):
            nm = '_%s_%s' % (s.fn, d.name); i = 0
            while nm in s.hn.values() or nm in s.hoisted: i += 1; nm = '_%s_%s%d' % (s.fn, d.name, i)
            s.hoisted.add(nm); c = s.init(t, d.init) if d.init is not None else s.zero(t); s.hoist.append('%s = %s' % (nm, c)); s.sc[-1][d.name] = (nm, t, False); s.gsc.add(nm); s.gl[nm] = t; return []
        boxed = d.name in s.ref0 and not (t[0] == 'a' or t[0] == 's')
        nm = s.uniq(d.name, t, boxed)
        if t[0] == 's' or t[0] == 'a':
            c = s.init(t, d.init) if d.init is not None else s.zero(t)
            if t[0] == 's' and d.init is not None and not isinstance(d.init, A.InitList): c = s.conv(s.ex(d.init), t)
            s.sc[-1][d.name] = (nm, t, False); return ['%s = %s' % (nm, c)]
        c = s.init(t, d.init) if d.init is not None else None
        s.sc[-1][d.name] = (nm, t, boxed)
        if boxed: return ['%s = [%s]' % (nm, c if c is not None else s.zero(t))]
        if c is None: return []
        r = ['%s = %s' % (nm, c)]
        if t[0] == 'p' and t[1][0] in 'nps' and not s.cls(t[1]) and not (t[1][0] == 'n' and t[1][2] == 1) and s.assigned.get(d.name, 0) == 1 and s.deref.get(d.name, 0) > 1 and c != 'None':
            s.sp[nm] = (nm + '_b', nm + '_o'); r.append('%s_b, %s_o = %s or _N' % (nm, nm, nm)); s.rt.add('_N')
        elif nm in s.sp: del s.sp[nm]
        return r
    def quals(s, t):
        q = []
        while t is not None and hasattr(t, 'type'): 
            q += getattr(t, 'quals', None) or []; t = t.type
            if isinstance(t, A.PtrDecl): return []
        return q
    def allconst(s, n):
        if isinstance(n, A.InitList): return all(s.allconst(x) for x in n.exprs)
        if isinstance(n, A.Constant): return True
        if isinstance(n, A.UnaryOp): return n.op in '+-' and s.allconst(n.expr)
        if isinstance(n, A.BinaryOp): return s.allconst(n.left) and s.allconst(n.right)
        if isinstance(n, A.Cast): return s.allconst(n.expr)
        return isinstance(n, A.ID) and n.name in s.enum
    def s_Assignment(s, n):
        l = s.loc(n.lvalue); t = l[-1]
        if t[0] == 's':
            if s.flat(t):
                e = s.ex(n.rvalue)
                if l[0] == 'B' and l[2] == '0' and simple(l[1]) and l[1] not in s.gsc and l[1] not in s.ptrs and not l[1].endswith('_b'):
                    if '.' in l[1] or l[1] in s.kept: return ['%s[:] = %s' % (l[1], e.c)]
                    return ['%s = %s' % (l[1], s.conv(e, t))]
                return ['%s[%s:%s] = %s' % (l[1], l[2], add(l[2], str(s.flat(t))), e.c)]
            e = s.ex(n.rvalue)
            if simple(l[1]) and '.' not in l[1] and l[1] not in s.kept and not isinstance(n.lvalue, A.UnaryOp): return ['%s = %s' % (l[1], s.conv(e, t))]
            return ['%s._set(%s)' % (l[1], e.c)]
        if n.op == '=' and isinstance(n.rvalue, A.Assignment) and n.rvalue.op == '=' :   # a = b = c
            r = s.s_Assignment(n.rvalue)
            l2 = s.loc(n.rvalue.lvalue)
            if ':=' not in str(l2) and '(' not in s.val(l2).c.replace('((', ''): return r + ['%s = %s' % (s.val(l).c, s.conv(s.val(l2), t))]
        tgt = s.val(l).c
        if n.op != '=':
            op = n.op[:-1]; e = s.ex(n.rvalue)
            if t[0] == 'n' and op in '+-*' and (isd(t) or not uns(t) and isi(e.t) or t[1] == 'z' and op != '-' and uns(e.t) and not e.dirty): return ['%s %s= %s' % (tgt, op, s.opd(e, t))]
            if ':=' in tgt: raise Bad('side effect in compound assignment')
            x = s.bin2(op, E(tgt, t), e); return ['%s = %s' % (tgt, s.conv(x, t))]
        return ['%s = %s' % (tgt, s.conv(s.ex(n.rvalue), t))]
    def s_UnaryOp(s, n):
        if n.op in ('++', '--', 'p++', 'p--'):
            l = s.loc(n.expr); t = l[-1]; tgt = s.val(l).c; d = '+' if '++' in n.op else '-'
            if ':=' in tgt: return [s.incr(n).c]
            if t[0] == 'n':
                if uns(t) and (d == '-' or t[1] == 'u'): return ['%s = (%s %s 1) & %d' % (tgt, tgt, d, (1 << 8*t[2]) - 1)]
                return ['%s %s= 1' % (tgt, d)]
            return ['%s = %s' % (tgt, s.padd(s.val(l), E('1', I, k=1), d).c)]
        e = s.ex(n); return [] if simple(e.c) or e.k is not None else [e.c]
    def s_ExprList(s, n): return [x for e in n.exprs for x in s.stmt(e)]
    def s_Cast(s, n): return s.stmt(n.expr)
    def s_Return(s, n):
        if n.expr is None: return ['return']
        t = s.ret
        if t[0] == 'v': return s.stmt(n.expr) + ['return']
        return ['return ' + s.conv(s.ex(n.expr), t, copy=False)]
    def s_If(s, n):
        c = s.cond(n.cond)
        if c == 'True': return s.block(n.iftrue)
        if c == 'False': return s.block(n.iffalse)
        a = s.block(n.iftrue); b = s.block(n.iffalse) if n.iffalse is not None else []
        if not a and not b: return [c] if '(' in c and re.search(r'\w\(|:=', c) else []
        if not a: return ['if not %s:' % c] + s.ind(b)
        r = ['if %s:' % c] + s.ind(a)
        if b:
            if b[0].startswith('if ') and isinstance(n.iffalse, A.If) and all(x[0] == ' ' or x.startswith(('elif ', 'else:')) for x in b[1:]): r += ['el' + b[0]] + b[1:]
            else: r += ['else:'] + s.ind(b)
        return r
    def s_Break(s, n):
        l = s.loops[-1]
        if l[0] == 'L':                                                  # resumable block: leave it, then break the loop outside
            l[2] = True; return [l[1] + 'b = True', 'break']
        if l[0] == 'S': l[2] = True
        return ['break']
    def do_continue(s):
        l = s.loops[-1]
        if l[0] == 'L': l[3] = True; return [l[1] + 'c = True', 'break']
        if l[0] == 'S': l[3] = True; return [l[1] + 'c = True', 'break']
        if l[0] == 'D': return ['if not %s:' % l[1], '    break', 'continue']
        return list(l[1]) + ['continue']
    def s_Continue(s, n): return s.do_continue()
    def s_While(s, n):
        c = s.cond(n.cond); s.loops.append(['W', []]); b = s.block(n.stmt); s.loops.pop(); return ['while %s:' % c] + s.ind(b)
    def s_DoWhile(s, n):
        c = s.cond(n.cond)
        if c == 'False' and not s.hasbrk(n.stmt): return s.block(n.stmt)
        s.loops.append(['D', c]); b = s.block(n.stmt); s.loops.pop()
        if c == 'False': return ['while True:'] + s.ind(b + ['break'])
        return ['while True:'] + s.ind(b + (['if not %s:' % c, '    break'] if c != 'True' else []))
    def hasbrk(s, n):
        if n is None or isinstance(n, (A.For, A.While, A.DoWhile)): return False
        if isinstance(n, (A.Break, A.Continue)): return True
        if isinstance(n, A.Switch): return any(isinstance(x, A.Continue) for x in s.walk(n))
        return any(s.hasbrk(c) for _, c in n.children())
    def walk(s, n):
        yield n
        for _, c in n.children(): yield from s.walk(c)
    def s_For(s, n):
        s.sc.append({}); r = s.for_(n); s.sc.pop(); return r
    def for_(s, n):
        pre = s.stmt(n.init) if n.init is not None else []; rg = s.rng(n)
        if rg:
            v, head, fix = rg; s.loops.append(['W', []]); b = s.block(n.stmt); s.loops.pop()
            ini = pre[:-1] if pre and rg[3:] == () and pre[-1].startswith(v + ' = ') else pre
            out = ini + ['for %s in %s:' % (v, head)] + s.ind(b)
            if fix: out += ['else:', '    ' + fix]
            return out
        c = s.cond(n.cond) if n.cond is not None else 'True'; st = s.stmt(n.next) if n.next is not None else []
        s.loops.append(['W', st]); b = s.block(n.stmt); s.loops.pop(); return pre + ['while %s:' % c] + s.ind(b + st)
    def rng(s, n):
        """(variable, range(...), statement for the exit value) when the loop is a plain count"""
        i = n.init; c = n.cond
        if isinstance(i, A.DeclList) and len(i.decls) == 1 and i.decls[0].init is not None: v, ini = i.decls[0].name, i.decls[0].init
        elif isinstance(i, A.Assignment) and i.op == '=' and isinstance(i.lvalue, A.ID): v, ini = i.lvalue.name, i.rvalue
        elif isinstance(i, A.ExprList) and isinstance(i.exprs[-1], A.Assignment) and i.exprs[-1].op == '=' and isinstance(i.exprs[-1].lvalue, A.ID): v, ini = i.exprs[-1].lvalue.name, i.exprs[-1].rvalue
        else: return None
        if isinstance(ini, A.Assignment): return None
        l = s.var(v)
        if not l or l[2] or not isi(l[1]) or l[0] in s.gsc: return None
        t = l[1]; nm = l[0]; mod, calls, members, ptrw = s.effects(n.stmt)
        if v in mod: return None
        a = s.conv(s.ex(ini), t)
        if ':=' in a: return None
        after = s.usedafter(v, n)
        # for (i = n; i > 0 && i--; )   and   for (i = n; i-- > 0; )
        if n.next is None and isinstance(c, A.BinaryOp):
            isv = lambda x: isinstance(x, A.ID) and x.name == v; pd = lambda x: isinstance(x, A.UnaryOp) and x.op == 'p--' and isv(x.expr); z = lambda x: isinstance(x, A.Constant) and x.value == '0'
            if c.op == '&&' and isinstance(c.left, A.BinaryOp) and c.left.op in ('>', '!=') and isv(c.left.left) and z(c.left.right) and pd(c.right): return nm, 'range(%s - 1, -1, -1)' % a, '%s = 0' % nm if after else None
            if c.op == '>' and pd(c.left) and z(c.right): return nm, 'range(%s - 1, -1, -1)' % a, ('%s = %d' % (nm, M8 if uns(t) else -1)) if after else None
            return None
        x = n.next
        if not (isinstance(c, A.BinaryOp) and isinstance(c.left, A.ID) and c.left.name == v): return None
        if isinstance(x, A.UnaryOp) and x.op in ('++', 'p++', '--', 'p--') and isinstance(x.expr, A.ID) and x.expr.name == v: step = 1 if '+' in x.op else -1
        elif isinstance(x, A.Assignment) and x.op in ('+=', '-=') and isinstance(x.lvalue, A.ID) and x.lvalue.name == v and isinstance(x.rvalue, A.Constant) and x.rvalue.type == 'int': step = int(x.rvalue.value)*(1 if x.op == '+=' else -1)
        else: return None
        if step > 0 and c.op not in ('<', '<=') or step < 0 and c.op not in ('>', '>='): return None
        if step < 0 and uns(t) and c.op == '>=': return None
        be = s.ex(c.right)
        if not isi(be.t): return None
        for q in s.walk(c.right):
            if isinstance(q, A.FuncCall) or isinstance(q, A.Assignment) or isinstance(q, A.UnaryOp) and q.op in ('++', '--', 'p++', 'p--'): return None
            if isinstance(q, A.ID) and (q.name in mod or q.name == v or (calls or ptrw) and (q.name in s.ref0 or q.name in s.gl and q.name not in s.enum and not s.var(q.name))): return None
            if isinstance(q, A.StructRef) and (q.field.name in members or calls and q.field.name not in ('size', 'size1', 'size2', 'n', 'p', 'dim', 'nx', 'ny', 'dimension', 'nbreak', 'ncontrol', 'spline_order', 'stride', 'tda', 'order')): return None
            if isinstance(q, (A.ArrayRef, )) and (calls or ptrw): return None
            if isinstance(q, A.UnaryOp) and q.op == '*' and (calls or ptrw): return None
        ct = s.arith(E('', t), be); b = s.conv(be, ct if not uns(t) or uns(ct) else ct)
        if not uns(t) and uns(ct) and be.k is None: pass
        if c.op == '<=': b = '%s + 1' % b
        if c.op == '>=': b = '%s - 1' % b
        h = 'range(%s)' % b if a == '0' and step == 1 else 'range(%s, %s)' % (a, b) if step == 1 else 'range(%s, %s, %d)' % (a, b, step)
        fix = None
        if after:
            if step == 1: fix = '%s = max(%s, %s)' % (nm, a, b)
            elif step == -1: fix = '%s = min(%s, %s)' % (nm, a, b)
            else: return None
            for q in s.walk(ini):
                if isinstance(q, A.ID) and (q.name in mod or q.name == v): return None
        return nm, h, fix
    def effects(s, n):
        mod, mem = set(), set(); calls = ptrw = False
        for q in s.walk(n) if n is not None else ():
            t = q.lvalue if isinstance(q, A.Assignment) else q.expr if isinstance(q, A.UnaryOp) and q.op in ('++', '--', 'p++', 'p--') else None
            if t is not None:
                while isinstance(t, A.StructRef) and t.type == '.': mem.add(t.field.name); t = t.name
                if isinstance(t, A.ID): mod.add(t.name)
                elif isinstance(t, A.StructRef): mem.add(t.field.name)
                else: ptrw = True
            if isinstance(q, A.FuncCall) and not (isinstance(q.name, A.ID) and (q.name.name in MATH1 or q.name.name in MATH2)): calls = True
            if isinstance(q, A.Decl) and q.name: pass
        return mod, calls, mem, ptrw
    def usedafter(s, v, loop):
        """is the counter read outside loops that set it first?"""
        def out(n, inside):
            if n is loop: return False
            if isinstance(n, A.For):
                i = n.init; i = i.exprs if isinstance(i, A.ExprList) else [i]
                if any(isinstance(x, A.Assignment) and x.op == '=' and isinstance(x.lvalue, A.ID) and x.lvalue.name == v for x in i) or isinstance(n.init, A.DeclList) and any(d.name == v for d in n.init.decls):
                    if loop not in list(s.walk(n.stmt)): return any(out(x.rvalue, 0) for x in i if isinstance(x, A.Assignment))
            if isinstance(n, A.Assignment) and n.op == '=' and isinstance(n.lvalue, A.ID) and n.lvalue.name == v: return out(n.rvalue, 0)
            if isinstance(n, A.ID): return n.name == v
            if isinstance(n, A.StructRef): return out(n.name, 0)
            return any(out(c, 0) for _, c in n.children())
        return out(s.body, 0)
    def s_Switch(s, n):
        e = s.ex(n.cond); s.pcn += 1; v = '_sw%d' % s.pcn; c0 = s.clean(e); out = []
        if simple(c0): v = c0
        else: out.append('%s = %s' % (v, c0))
        its = n.stmt.block_items if isinstance(n.stmt, A.Compound) else [n.stmt]; g = []
        for x in its or []:
            while isinstance(x, (A.Case, A.Default)):
                lab = s.cint(x.expr) if isinstance(x, A.Case) else None
                if g and not g[-1][1]: g[-1][0].append(lab)
                else: g.append(([lab], []))
                st = x.stmts or []
                if len(st) >= 1 and isinstance(st[0], (A.Case, A.Default)): x = st[0]; continue
                g[-1][1].extend(st); x = None
            if x is not None and g: g[-1][1].append(x)
        def term(L): 
            if not L: return False
            x = L[-1]
            if isinstance(x, (A.Break, A.Return, A.Continue, A.Goto)): return True
            if isinstance(x, A.Compound): return term(x.block_items or [])
            if isinstance(x, A.If): return x.iffalse is not None and term([x.iftrue]) and term([x.iffalse])
            if isinstance(x, A.DoWhile): return any(isinstance(q, A.Return) for q in s.walk(x)) and term([x.stmt])
            return False
        def trim(L):
            L = list(L)
            if L and isinstance(L[-1], A.Break): return L[:-1]
            if L and isinstance(L[-1], A.Compound): return L[:-1] + [A.Compound(trim(L[-1].block_items or []))]
            return L
        full = []
        for i, (labs, L) in enumerate(g):
            L = list(L); j = i
            while not term(L) and j + 1 < len(g): j += 1; L += g[j][1]
            full.append((labs, trim(L)))
        lp = ['S', '_sw%d' % s.pcn, False, False]; need = any(s.hasbrk2(x) for _, L in full for x in L)
        if need: s.loops.append(lp)
        arms = []; dflt = None; s.sc.append({})
        for labs, L in full:
            b = []
            for x in L: b += s.stmt(x)
            if None in labs: dflt = b
            else: arms.append((labs, b))
        s.sc.pop()
        r = []
        for i, (labs, b) in enumerate(arms): r += ['%s %s:' % ('elif' if i else 'if', '%s == %d' % (v, labs[0]) if len(labs) == 1 else '%s in (%s)' % (v, ', '.join(map(str, labs))))] + s.ind(b)
        if dflt is not None: r += (['else:'] + s.ind(dflt)) if arms else dflt
        if need:
            s.loops.pop(); r = ['while True:'] + s.ind(r + ['break'])
            if lp[3]: r = [lp[1] + 'c = False'] + r + ['if %sc:' % lp[1]] + s.ind(s.do_continue())
        return out + r
    def hasbrk2(s, n):
        if n is None or isinstance(n, (A.For, A.While, A.DoWhile, A.Switch)): return False if not isinstance(n, A.DoWhile) else s.hasbrk2(n.stmt)
        return isinstance(n, A.Break) or any(s.hasbrk2(c) for _, c in n.children())
    def s_Goto(s, n): return ['raise _Goto_' + n.name]
    def s_Label(s, n): return s.stmt(n.stmt)
    # ------------------------------------------------ functions and files
    def func(s, d):
        ft = s.typ(d.decl.type); name = d.decl.name; s.ret = ft[1]; s.sc = [{}]; s.names = {}; s.sp = {}; s.tmp = 0; s.pcn = 0; s.loops = []; s.fn = name; s.lab = {}; s.gdefs = set(); s.ref = set(); s.gsc = set(); s.body = d.body
        s.gotos = {q.name for q in s.walk(d.body) if isinstance(q, A.Goto)}; s.inl = True
        s.ref0 = set(); s.assigned = {}; s.deref = {}; s.kept = set(); s.ptrs = set(); s.refd = {pn(q.name) for q in s.walk(d.body) if isinstance(q, A.ID) and q.name in s.gl}
        def base(x):
            while isinstance(x, A.StructRef) and x.type == '.': x = x.name
            return x
        direct = set()
        for q in s.walk(d.body):
            if isinstance(q, A.FuncCall) and q.args:
                for a in q.args.exprs:
                    if isinstance(a, A.UnaryOp) and a.op == '&': direct.add(id(a))
            if isinstance(q, A.UnaryOp) and q.op == '&':
                x = q.expr
                if isinstance(x, A.ID): s.ref0.add(x.name)
                if id(q) not in direct and isinstance(base(x), A.ID): s.kept.add(pn(base(x).name))
            if isinstance(q, A.UnaryOp) and q.op in ('++', '--', 'p++', 'p--') and isinstance(q.expr, A.ID): s.assigned[q.expr.name] = s.assigned.get(q.expr.name, 0) + 1
            if isinstance(q, A.Assignment) and isinstance(q.lvalue, A.ID): s.assigned[q.lvalue.name] = s.assigned.get(q.lvalue.name, 0) + 1
            if isinstance(q, A.Decl) and q.name: s.assigned[q.name] = s.assigned.get(q.name, 0) + (1 if q.init is not None else 5)
            if isinstance(q, A.ArrayRef) and isinstance(q.name, A.ID): s.deref[q.name.name] = s.deref.get(q.name.name, 0) + 1
            if isinstance(q, (A.For, A.While)):
                for w in s.walk(q):
                    if isinstance(w, A.ArrayRef) and isinstance(w.name, A.ID): s.deref[w.name.name] = s.deref.get(w.name.name, 0) + 2
        ps = d.decl.type.args.params if d.decl.type.args else []; names = []; top = []
        for p in ps:
            if isinstance(p, A.EllipsisParam): names.append('*_va'); continue
            if not isinstance(p, A.Decl): 
                if s.ptyp(p) != V: names.append('_unused%d' % len(names))
                continue
            t = s.ptyp(p); nm = pn(p.name); boxed = p.name in s.ref0 and t[0] != 's'; names.append(nm); s.names[nm] = (t, boxed); s.sc[0][p.name] = (nm, t, boxed)
            if boxed: top.append('%s = [%s]' % (nm, nm))
            elif t[0] == 's':
                if any(isinstance(q, A.Assignment) and isinstance(b := s.rootv(q.lvalue), A.ID) and b.name == p.name for q in s.walk(d.body)) or p.name in s.ref0: top.append('%s = %s' % (nm, 'list(%s)' % nm if s.flat(t) else nm + '.copy()'))
            elif t[0] == 'p' and not s.cls(t[1]) and t[1][0] in 'nps' and not (t[1][0] == 'n' and t[1][2] == 1) and not s.assigned.get(p.name) and s.deref.get(p.name, 0) > 1: s.sp[nm] = (nm + '_b', nm + '_o'); s.rt.add('_N'); top.append('%s_b, %s_o = %s or _N' % (nm, nm, nm))
        s.sc.append({}); b = s.seq(d.body.block_items or []); s.sc.pop()
        gv = set()
        for q in s.walk(d.body):
            t = q.lvalue if isinstance(q, A.Assignment) else q.expr if isinstance(q, A.UnaryOp) and q.op in ('++', '--', 'p++', 'p--') else None
            if isinstance(t, A.ID) and t.name in s.gl and t.name in s.defd and s.gl[t.name][0] in 'np' and t.name not in s.names and not s.isparam(d, t.name): gv.add(s.hn.get(t.name, pn(t.name)))
        for h in s.gsc:
            if any(re.search(r'(^|[^\w.])%s( [-+*/%%&|^]?=[^=]| :=)' % re.escape(h), l) for l in b): gv.add(h)
        if gv: top.insert(0, 'global ' + ', '.join(sorted(gv)))
        if name in s.opts.get('replace', {}): b = s.opts['replace'][name]; top = []
        top += s.opts.get('top', {}).get(name, [])
        L = ['def %s(%s):' % (s.hn.get(name, pn(name)), ', '.join(names))] + s.ind(top + b)
        return ['class _Goto_%s(Exception): pass' % g for g in sorted(s.gdefs) if g not in s.gall and not s.gall.add(g)] + L
    def isparam(s, d, n): return any(isinstance(p, A.Decl) and p.name == n for p in (d.decl.type.args.params if d.decl.type.args else []))
    def rootv(s, n):
        while True:
            if isinstance(n, A.StructRef) and n.type == '.': n = n.name
            elif isinstance(n, A.ArrayRef): n = n.name
            else: return n
    def typedef(s, n):
        t = n.type
        if isinstance(t, A.TypeDecl) and isinstance(t.type, (A.Struct, A.Union)): s.td[n.name] = s.struct(t.type, n.name if t.type.name is None else None)
        else: s.td[n.name] = s.typ(t)
    def skip(s, name): return s.opts['skip'](name) if 'skip' in s.opts else False
    def run(s):
        s.sc = None; s.sp = {}; s.defd = set(); s.hn = {}; s.tmp = 0; s.gall = set(); s.hoisted = set(); s.kept = set(); s.gsc = set(); s.ref = set(); s.fn = ''; s.names = {}; s.testing_ = 0; s.inl = False
        fdefs = {n.decl.name: n for n in s.ast.ext if isinstance(n, A.FuncDef)}; s.defd |= {k for k in fdefs if not s.skip(k)}
        for n in s.ast.ext:
            if isinstance(n, A.Decl) and n.name and not isinstance(n.type, A.FuncDecl) and 'extern' not in (n.storage or []): s.defd.add(n.name)
        code = []; data = []; tent = {}
        for n in s.ast.ext:
            if isinstance(n, A.Typedef): s.typedef(n)
            elif isinstance(n, A.Decl):
                if n.name is None: s.typ(n.type); continue
                t = s.typ(n.type)
                if t[0] == 'a' and t[2] is None and n.init is not None:
                    k = len(n.init.exprs) if isinstance(n.init, A.InitList) else len(n.init.value)
                    if isinstance(n.init, A.InitList) and t[1][0] == 'a' and not isinstance(n.init.exprs[0], A.InitList): k //= s.cells(t[1])
                    t = ('a', t[1], k)
                s.gl[n.name] = t
                if t[0] == 'f' or 'extern' in (n.storage or []) and n.init is None: continue
                if s.skip(n.name): continue
                if n.init is None: tent.setdefault(n.name, len(data)); data.append((n.name, None, t)); continue
                s.sc = None
                try: c = s.init(t, n.init) if t[0] in 'as' else s.conv(s.ex(n.init), t)
                except Bad as x: s.skipped.append((n.name, str(x))); s.defd.discard(n.name); continue
                if n.name in tent: data[tent[n.name]] = (n.name, None, None)
                data.append((n.name, c, t))
            elif isinstance(n, A.FuncDef):
                s.gl[n.decl.name] = s.typ(n.decl.type)
        done = []; fcode = []
        for n in s.ast.ext:
            if isinstance(n, A.FuncDef) and not s.skip(n.decl.name):
                try: fcode.append((n.decl.name, s.func(n), 'static' in (n.decl.storage or [])))
                except (Bad, KeyError, AttributeError, TypeError, StopIteration, RecursionError, IndexError, ValueError) as x:
                    s.skipped.append((n.decl.name, '%s: %s' % (type(x).__name__, x)))
                    if s.opts.get('raise'): raise
        s.data = [(n, c if c is not None else s.zero(t)) for n, c, t in data if t is not None]; s.fcode = fcode
        return s
    def structs(s, names):
        out = []; done = set()
        def one(n):
            if n in done or n not in s.st: return
            done.add(n)
            for _, t in s.st[n]:
                b = t
                while b[0] == 'a': b = b[1]
                if b[0] == 's' and not s.flat(b): one(b[1])
            f = s.st[n]; ps = []; body = []; cp = []; ze = []
            for a, t in f:
                p = pn(a)
                if t[0] == 'a' or t[0] == 's': ps.append(p + '=None'); body.append('self.%s = %s if %s is None else %s' % (p, s.zero(t), p, p)); cp.append(('list(self.%s)' % p) if t[0] == 'a' and not s.cls(t[1]) or s.flat(t) else '_sarr([x.copy() for x in self.%s])' % p if t[0] == 'a' else 'self.%s.copy()' % p)
                else: ps.append('%s=%s' % (p, s.zero(t))); body.append('self.%s = %s' % (p, p)); cp.append('self.' + p)
            sl = ', '.join(repr(pn(a)) for a, _ in f)
            L = ['class %s(_Struct):' % pn(n), '    __slots__ = (%s%s)' % (sl, ',' if len(f) == 1 else ''), '    def __init__(self%s):' % ''.join(', ' + p for p in ps)] + ['        ' + b for b in body] + ['    def copy(self):', '        return %s(%s)' % (pn(n), ', '.join(cp))]
            out.append((n, L))
        for n in names: one(n)
        return out
