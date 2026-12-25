"""Translates the instantiated C++ functions written by cxxast into Python.

Part of Numerical_Methods_Library.  MIT License.

Memory model: a pointer, an iterator or a reference to a number is a pair (container, key); an object is the
Python object itself; std::vector, std::array, std::pair and std::tuple are lists; std::complex is complex."""
import json, sys, re, os, keyword, collections
IN, OUT, INC = sys.argv[1:4]
F, C, V, TY = {}, {}, {}, []
for l in open(IN):
    o = json.loads(l); k = o['k']
    if k == 'f': F[o['id']] = o
    elif k == 'c': C[o['id']] = o
    elif k == 'v': V[o['v']['id']] = o
    elif k == 'types': TY = o['types']
F = {i: o for i, o in F.items() if 'cls' not in o or o['cls'] in C}   # bodies of lambdas are written where they appear
BUILT = set('abs int float range len complex list max min bool isinstance str tuple dict set sum any all print self super object round sorted zip map filter next iter pow id type nan inf'.split()) | set(keyword.kwlist) | {'match', 'case'}
OPN = {'+': 'add', '-': 'sub', '*': 'mul', '/': 'div', '%': 'mod', '==': 'eq', '!=': 'ne', '<': 'lt', '>': 'gt', '<=': 'le', '>=': 'ge', '+=': 'iadd', '-=': 'isub', '*=': 'imul', '/=': 'idiv', '%=': 'imod', '[]': 'item', '()': 'call', '++': 'inc', '--': 'dec', '=': 'assign', '!': 'not', '->': 'arrow', '<<': 'lshift', '>>': 'rshift', '^': 'xor', '&': 'and', '|': 'or', '<<=': 'ilshift', '>>=': 'irshift', '&=': 'iand', '|=': 'ior', '^=': 'ixor', '~': 'inv', ',': 'comma'}
unknown = collections.Counter(); notes = collections.Counter()
import overrides as OV
def clean(s): return s.replace(INC + '/', '').replace(os.path.abspath(INC) + '/', '')
# ------------------------------------------------------------------ types
def T(t): return TY[t]
def strip(t):
    t = T(t)
    while t['k'] == 'r': t = T(t['to'])
    return t
def cname(t): return t.get('n', '') if t['k'] == 'c' else ''
ITER = ('__gnu_cxx::__normal_iterator', 'std::reverse_iterator', 'std::back_insert_iterator', 'std::_Bit_iterator', 'std::_Deque_iterator')
SMART = ('std::shared_ptr', 'std::unique_ptr', 'std::__shared_ptr', 'std::__shared_ptr_access')
SEQ = ('std::vector', 'std::array', 'std::deque', 'std::initializer_list', 'std::pair', 'std::tuple', 'std::list')
def box(t):
    """values that Python copies on assignment"""
    k = t['k']
    if k in ('b', 'i', 'u', 'f', 'p', 'x', 'fn', 'z', 'v'): return True
    if k == 'c': n = t['n']; return n == 'std::complex' or n in ITER or n in SMART or n.startswith(('std::function', 'std::basic_string', 'std::chrono', 'std::_Bind')) or t.get('lambda', False)
    return False
def zero(t):
    k = t['k']
    if k == 'b': return 'False'
    if k in 'iu': return '0'
    if k == 'f': return '0.0'
    if k in ('p', 'fn', 'z'): return 'None'
    if k == 'r': return zero(T(t['to']))
    if k == 'x': return '0j'
    if k == 'a': return many(zero(T(t['to'])), str(t.get('n', 0)), T(t['to']))
    n = cname(t)
    if n == 'std::complex': return '0j'
    if n in ('std::vector', 'std::deque', 'std::initializer_list', 'std::list'): return '[]'
    if n == 'std::array': return many(zero(T(t['ta'][0]['t'])), str(t['ta'][1]), T(t['ta'][0]['t']))
    if n in ('std::pair', 'std::tuple'): return '[' + ', '.join(zero(T(a['t'])) for a in t['ta'] if isinstance(a, dict)) + ']'
    if n.startswith('std::basic_string'): return "''"
    if n.startswith(('std::atomic', 'std::__atomic')): return '_Atomic(0)'
    if t.get('ours') and 'id' in t: return '\x01c%d\x02()' % t['id']
    if t.get('drop'): return 'None'
    if n.startswith('std::') and n.split('::')[-1] in OV.STDCLS: return '_' + n.split('::')[-1] + '()'
    return 'None'
def many(z, n, t): return '[%s]*%s' % (z, n) if box(t) else '[%s for _ in range(%s)]' % (z, n)
def isf(t): return t['k'] == 'f' or cname(t) == 'std::complex'
def bare(s): return s.isidentifier() or re.fullmatch(r'[\w.]+', s) is not None
def par(s):
    if re.fullmatch(r"[\w.\x01\x02]+", s): return s
    d = 0
    if s[0] in '([' or re.match(r'[\w.\x01\x02]+[(\[]', s):
        for i, c in enumerate(s):
            if c in '([{': d += 1
            elif c in ')]}':
                d -= 1
                if d == 0:
                    if i == len(s) - 1: return s
                    if s[i+1] not in '[(.': break
            elif d == 0 and not (c.isalnum() or c in '_.\x01\x02'): break
    return '(' + s + ')'
def globnames(n):
    """names of functions, classes and variables of the module that the body uses"""
    r = set()
    def f(m):
        if not m or not isinstance(m[0], str): return
        q = m[2] if m[0] in ('call', 'fun') else m[3] if m[0] == 'opcall' else None
        if isinstance(q, dict) and 'n' in q and 'cls' not in q: r.add(base(q))
        if m[0] == 'var' and m[2].get('g'): r.add(re.sub(r'\W', '_', m[2]['n']))
        if m[0] in ('ctor', 'init', 'call', 'mcall') and isinstance(m[1], int) and T(m[1])['k'] == 'c': r.add(T(m[1])['n'].split('::')[-1])
    walk(n, f); return r
# ------------------------------------------------------------------ pre-scan: classes that need a default constructor
needdef = set(); ctors = collections.defaultdict(list); assigned_g = set()
def walk(n, f):
    if isinstance(n, dict):
        for v in n.values(): walk(v, f)
    elif isinstance(n, list):
        f(n)
        for v in n:
            if isinstance(v, (list, dict)): walk(v, f)
def scan0(n):
    if not n or not isinstance(n[0], str): return
    if n[0] == 'ctor' and n[2] is None and n[4]['w'] == 'def':
        t = T(n[1]); nd(t)
    if n[0] in ('init', 'zero'): nd(T(n[1]))
def nd(t):
    if t['k'] in 'ar': nd(T(t['to']))
    if t['k'] == 'c':
        if 'id' in t and t.get('ours'): needdef.add(t['id'])
        for a in t.get('ta', []):
            if isinstance(a, dict) and T(a['t'])['k'] in 'ca' and not T(a['t']).get('drop'): nd(T(a['t']))
for o in list(F.values()) + list(V.values()) + list(C.values()): walk(o, scan0)
for o in F.values():
    if o.get('ctor'): ctors[o['cls']].append(o)
for i, o in C.items():
    for f in o['f']: nd(T(f['t']))
# static variables whose first value depends on arguments are treated as ordinary variables
dyn = set()
def scand(n):
    if n and n[0] == 'decl':
        for v in n[1]:
            if v.get('static') and 'init' in v:
                z = []; walk(v['init'], lambda m: z.append(1) if m and m[0] == 'var' and not m[2].get('g') else None); la = []; walk(v['init'], lambda m: la.append(1) if m and m[0] == 'lambda' else None)
                if z and not la: dyn.add(v['id'])
def undyn(n):
    if n and n[0] == 'decl':
        for v in n[1]:
            if v['id'] in dyn: v.pop('static', None)
    if n and n[0] == 'var' and n[2]['id'] in dyn: n[2].pop('g', None)
for o in F.values(): walk(o, scand)
for o in F.values(): walk(o, undyn)
# ------------------------------------------------------------------ global variables that are modified
def lvroot(n):
    while n and n[0] in ('idx', 'mem', 'cast'): n = n[2] if n[0] == 'idx' else n[3]
    return n
def scan1(n):
    if not n or not isinstance(n[0], str): return
    def g(m):
        if m and m[0] == 'var' and m[2].get('g'): assigned_g.add(m[2]['id'])
    if n[0] == 'asg': g(n[3])
    if n[0] == 'un' and n[2] in ('++', '--', 'p++', 'p--', '&'): g(n[3])
    if n[0] in ('call', 'mcall', 'opcall', 'ctor'):
        f = n[3] if n[0] == 'opcall' else n[2]
        a = n[3] if n[0] in ('call', 'ctor') else n[4]
        if f:
            pt = f['pt']
            if n[0] == 'opcall' and 'cls' in f and len(a) == len(pt) + 1: a = a[1:]
            for x, p in zip(a, pt):
                p = T(p)
                if p['k'] == 'r' and not p['c'] and not p.get('rv'): g(x)
for o in list(F.values()) + list(V.values()): walk(o, scan1)

class Fn:
    """one function, method or lambda body"""
    def __init__(self, o, outer=None):
        self.o = o; self.outer = outer; self.names = {}; self.used = set() if outer is None else set(outer.used); self.boxed = set() if outer is None else set(outer.boxed); self.refs = set() if outer is None else set(outer.refs)
        self.objref = set() if outer is None else set(outer.objref); self.tmp = 0; self.pre = []; self.assigned = collections.Counter(); self.local = set(); self.depth = 0; self.nonlocals = set(); self.byval = {} if outer is None else dict(outer.byval); self.labels = {}
        if outer: self.names = dict(outer.names)
    # ---- names
    def nm(self, i, n):
        if i in self.names: return self.names[i]
        n = n or '_a'; n = re.sub(r'\W', '_', n); b = n + '_' if n in BUILT else n
        if b in self.taken: b = b.rstrip('_') + '_v'
        while b.startswith('__'): b = b[1:]
        k = b; j = 1
        while k in self.used: j += 1; k = '%s%s%d' % (b, '_' if b[-1].isdigit() else '', j)
        self.used.add(k); self.names[i] = k; self.local.add(i); return k
    def t_(self): r = self; self.tmp += 1; k = '_t%d' % self.tmp; return k
    # ---- analysis: which local variables need a box
    def analyse(self, body):
        def var(n): return n[2]['id'] if n and n[0] == 'var' and not n[2].get('g') and 'fun' not in n else None
        def mark(n):
            i = var(n)
            if i is not None and box(strip(n[2]['t'])) and T(n[2]['t'])['k'] != 'r': self.boxed.add(i)
            if n and n[0] == 'cond': mark(n[3]); mark(n[4])
        def f(n):
            if not n or not isinstance(n[0], str): return
            k = n[0]
            if k == 'un' and n[2] == '&': mark(n[3]); i = var(n[3]); self.objref.add(i)
            if k == 'asg' or k == 'un' and n[2] in ('++', '--', 'p++', 'p--'):
                i = var(n[3])
                if i is not None: self.assigned[i] += 1
            if k == 'opcall' and n[2] in ('=', '+=', '-=', '*=', '/=', '++', '--') and n[4]:
                i = var(n[4][0]); 
                if i is not None: self.assigned[i] += 1
            if k in ('call', 'mcall', 'opcall', 'ctor', 'icall'):
                fr = n[3] if k == 'opcall' else n[2] if k != 'icall' else None; a = n[3] if k in ('call', 'ctor', 'icall') else n[4]
                if fr and k == 'ctor' and T(n[1])['k'] == 'c' and not T(n[1]).get('ours'): fr = None
                if fr:
                    e = fr.get('ext', '')
                    if e in OV.INLINE or k == 'opcall' and e.startswith('std::') and not e.startswith('std::function'): return
                    if k == 'mcall' and e.startswith(('std::', '__gnu')) and not e.startswith('std::function'): return
                    pt = fr['pt']; a2 = a[1:] if k == 'opcall' and len(a) == len(pt) + 1 else a
                    for x, p in zip(a2, pt):
                        p = T(p)
                        if p['k'] == 'r' and not p['c'] and not p.get('rv'): mark(x)
                if k == 'call' and fr and fr.get('ext') == 'std::tie': pass
            if k == 'decl':
                for v in n[1]:
                    t = T(v['t'])
                    if t['k'] == 'r' and not t['c'] and 'init' in v: mark(v['init']); self.objref.add(var(v['init']))
        walk(body, f)
    # ---- values
    def e(self, n):
        k = n[0]; return getattr(self, 'e_' + k)(n)
    def e_none(self, n): return 'None'
    def e_int(self, n): return n[2]
    def e_bool(self, n): return 'True' if n[2] != '0' else 'False'
    def e_flt(self, n):
        x = float.fromhex(n[2]) if n[2] not in ('inf', '-inf', 'nan', '-nan') else float(n[2])
        if x != x: return '_nan'
        if x in (float('inf'), -float('inf')): return '_inf' if x > 0 else '-_inf'
        return repr(x)
    def e_str(self, n): return repr(clean(n[2]))
    def e_null(self, n): return 'None'
    def e_this(self, n): return '([self], 0)'
    def e_unk(self, n):
        if n[2] == 'CXXTypeidExpr': return "'the integer type'"
        notes[str(n[2])] += 1; return '0' if n[2] == 'SourceLocExpr' else '_unsupported(%r)' % n[2]
    def e_inhctor(self, n): return '\x01k%d\x02(%s)' % (n[2]['id'], ', '.join(self.nm(p['id'], p['n']) for p in self.o['p'] if not p['drop']))
    def e_zero(self, n): return zero(T(n[1]))
    def e_fun(self, n):
        f = n[2]
        if 'ext' in f: return self.extname(f)
        return self.fref(f)
    def fref(self, f): return '\x01f%d\x02' % f['id']
    def lv(self, n):
        k = n[0]
        if k == 'var':
            v = n[2]; i = v['id']; t = T(v['t'])
            if v.get('g'):
                if 'ext' in v: return ('val', self.extvar(v))
                if i in assigned_g and box(strip(v['t'])): return ('item', '\x01v%d\x02' % i, '0')
                return ('val', '\x01v%d\x02' % i)
            x = self.nm(i, v['n'])
            if self.outer is not None and i not in self.local: self.touch(i)
            if i in self.boxed: return ('item', x, '0')
            if i in self.refs: return ('ref', x)
            return ('name', x)
        if k == 'mem':
            t = T(n[5]); obj = self.deref(n[3]) if n[4] else self.e(n[3])
            bt = strip_ptr(self.typ(n[3]))
            if cname(bt) == 'std::pair': return ('item', obj, '0' if n[2] == 'first' else '1')
            if t['k'] == 'r' and not t['c'] and box(strip(n[5])): return ('ref', '%s.%s' % (par(obj), fld(n[2])))
            return ('attr', par(obj), fld(n[2]))
        if k == 'idx':
            b = n[2]; i = unmask(self.e(n[3]))
            if b[0] == 'cast' and b[2] == 'ArrayToPointerDecay': return ('item', par(self.e(b[3])), i)
            p = self.e(b)
            m = re.fullmatch(r'\((.+), 0\)', p)
            if m and balanced(m.group(1)): return ('item', par(m.group(1)), i)
            if not bare(p): q = self.t_(); return ('item', '(%s := %s)[0]' % (q, p), '%s[1] + %s' % (q, par(i)))
            return ('item', p + '[0]', p + '[1]' if i == '0' else '%s[1] + %s' % (p, par(i)))
        if k == 'un':
            if n[2] == '*': return self.ptr(n[3])
            if n[2] in ('++', '--'): x = self.lv(n[3]); self.pre_side(self.incr(n)); return x
        if k == 'cond': return ('ref', '%s if %s else %s' % (self.ref(n[3]), self.e(n[2]), self.ref(n[4])))
        if k == 'opcall':
            o = n[2]; a = n[4]; t0 = strip(self.tid(a[0])) if a else {}
            f = n[3]
            if f and 'ext' in f:
                if o == '[]':
                    if cname(t0) in ITER: p = self.e(a[0]); p, q = self.once(p); return ('item', '%s[0]' % p, '%s[1] + %s' % (q, par(self.e(a[1]))))
                    return ('item', par(self.e(a[0])), unmask(self.e(a[1])))
                if o == '*':
                    if cname(t0) in SMART: return ('val', self.e(a[0]))
                    return self.ptr(a[0])
                if o in ('=', '+=', '-=', '*=', '/='): x = self.lv(a[0]); self.pre_side(self.opcall_asg(n)); return x
                if o in ('++', '--'): x = self.lv(a[0]); self.pre_side(self.iterinc(n, True)); return x
            elif f:
                r = T(f['ret'])
                if r['k'] == 'r' and not r['c'] and box(strip(f['ret'])): return ('ref', self.callours(n, raw=True))
        if k == 'mcall' and 'ext' in n[2]:
            m = n[2]['n']; ob = lambda: par(self.deref(n[3]) if n[5] else self.e(n[3]))
            if m in ('back', 'front', 'at'): return ('item', ob(), '-1' if m == 'back' else '0' if m == 'front' else self.e(n[4][0]))
        if k in ('call', 'mcall') and n[2] and 'ext' not in n[2]:
            r = T(n[2]['ret'])
            if r['k'] == 'r' and not r['c'] and box(strip(n[2]['ret'])): return ('ref', self.callours(n, raw=True))
        if k == 'call' and n[2].get('ext') == 'std::get': return ('item', par(self.e(n[3][0])), str(n[2]['ta'][0]))
        if k == 'asg': self.pre_side(self.asg(n, stmt=True)); return self.lv(n[3])
        if k == 'cast' and n[2] in ('DerivedToBase', 'NoOp'): return self.lv(n[3])
        return ('val', self.e(n))
    def pre_side(self, s): self.pre.append(s)
    def once(self, p):
        if bare(p): return p, p
        q = self.t_(); return '(%s := %s)' % (q, p), q
    def ptr(self, n):
        """lvalue of *pointer"""
        if n[0] == 'this': return ('val', 'self')
        if n[0] == 'un' and n[2] == '&': return self.lv(n[3])
        if n[0] == 'un' and n[2] in ('p++', 'p--') or n[0] == 'opcall' and n[2] in ('++', '--'): p = self.e(n); q = self.t_(); return ('item', '(%s := %s)[0]' % (q, p), q + '[1]')
        p = self.e(n); a, b = self.once(p); m = re.fullmatch(r'\((.+), ([\w.]+)\)', p)
        if m and balanced(m.group(1)): return ('item', par(m.group(1)), m.group(2))
        return ('item', a + '[0]', b + '[1]')
    def read(self, l):
        k = l[0]
        if k in ('name', 'val'): return l[1]
        if k == 'item': return '%s[%s]' % (l[1], l[2])
        if k == 'attr': return '%s.%s' % (l[1], l[2])
        p, q = self.once(l[1]); return '%s[0][%s[1]]' % (p, q)
    def mkref(self, l):
        k = l[0]
        if k == 'item': return '(%s, %s)' % (l[1], l[2])
        if k == 'attr': return '(%s.__dict__, %r)' % (l[1], l[2])
        if k == 'ref': return l[1]
        return '([%s], 0)' % l[1]
    def ref(self, n): return self.mkref(self.lv(n))
    def deref(self, n):
        """object that a pointer points to"""
        if n[0] == 'this': return 'self'
        if n[0] == 'opcall' and n[2] == '->' and n[4]:
            t = strip(self.tid(n[4][0]))
            if cname(t) in SMART: return self.e(n[4][0])
            if cname(t) in ITER: return self.read(self.ptr(n[4][0]))
        if n[0] == 'mcall' and n[2]['n'] == 'get' and cname(strip(self.tid(n[3]))) in SMART: return self.e(n[3])
        return self.read(self.ptr(n))
    def tid(self, n):
        k = n[0]
        if k == 'var': return n[2]['t']
        if k == 'mem': return n[5]
        return n[1]
    def typ(self, n): return strip(self.tid(n))
    def e_var(self, n): return self.read(self.lv(n))
    def e_mem(self, n): return self.read(self.lv(n))
    def e_idx(self, n): return self.read(self.lv(n))
    def e_mfun(self, n): return '%s.\x01m%d\x02' % (par(self.e(n[3])), n[2]['id'])
    # ---- operators
    def e_un(self, n):
        o = n[2]; t = T(n[1])
        if o == '*': return self.read(self.ptr(n[3]))
        if o == '&':
            x = n[3]
            if x[0] == 'fun': return self.e(x)
            if x[0] == 'mfun': return self.e(x)
            if box(self.typ(x)): return self.ref(x)
            l = self.lv(x)
            return self.mkref(l) if l[0] == 'item' else '([%s], 0)' % self.read(l)
        if o in ('++', '--', 'p++', 'p--'): return self.incr(n, False)
        a = self.e(n[3])
        if o == '-':
            if t['k'] == 'u': return '(-%s & %s)' % (par(a), mask(t))
            return '-' + (par(a) if not re.fullmatch(r'[\d.e+-]+', a) or a[0] == '-' else a)
        if o == '+': return a
        if o == '!': return 'not ' + par(a) if True else a
        if o == '~': return '(~%s & %s)' % (par(a), mask(t)) if t['k'] == 'u' else '~' + par(a)
        if o in ('__extension__', '__real', '__imag'): return a
        raise Exception('unary ' + o)
    def incr(self, n, stmt=True):
        o = n[2]; l = self.lv(n[3]); t = self.typ(n[3]); d = '+' if '+' in o else '-'
        if ':=' in str(l): r = self.mkref(l); q = self.t_(); self.pre.append('%s = %s' % (q, r)); l = ('ref', q)
        if t['k'] == 'p':
            x = self.read(l); new = '(%s[0], %s[1] %s 1)' % (x, x, d)
        else: x = self.read(l); new = '%s %s 1' % (x, d)
        if t['k'] == 'u' and d == '-': new = '(%s) & %s' % (new, mask(t))
        if stmt: return self.store(l, new) if t['k'] == 'p' or t['k'] == 'u' and d == '-' or l[0] == 'name' and not bare(l[1]) else '%s %s= 1' % (x, d)
        if l[0] == 'name':
            return '(%s := %s)' % (x, new) if o[0] != 'p' else '(%s, %s := %s)[0]' % (x, x, new)
        r = self.mkref(l); return '%s(%s, %s1)' % ('_postinc' if o[0] == 'p' else '_preinc', r, '-' if d == '-' else '')
    def store(self, l, v):
        k = l[0]
        if k == 'name': return '%s = %s' % (l[1], v)
        if k == 'item': return '%s[%s] = %s' % (l[1], l[2], v)
        if k == 'attr': return '%s.%s = %s' % (l[1], l[2], v)
        if k == 'ref': p, q = self.once(l[1]); return '%s[0][%s[1]] = %s' % (l[1], q, v) if p == q else '_wr(%s, %s)' % (l[1], v)
        return '_asg(%s, %s)' % (l[1], v)
    def arith(self, o, a, b, t, ta, tb, rb=None):
        """a o b computed in type t"""
        if t['k'] == 'f':
            if o == '/':
                if re.fullmatch(r'[\d.e+-]+', b) and float(b) != 0: return '%s/%s' % (par(a), b)
                return '_div(%s, %s)' % (a, b)
            return '%s %s %s' % (paro(a, o, 0), o, paro(b, o, 1))
        if t['k'] in 'iu':
            if o == '/': return '%s//%s' % (par(a), par(b)) if t['k'] == 'u' else '_idiv(%s, %s)' % (a, b)
            if o == '%': return '%s %% %s' % (par(a), par(b)) if t['k'] == 'u' else '_imod(%s, %s)' % (a, b)
            r = '%s %s %s' % (paro(a, o, 0), o, paro(b, o, 1))
            if t['k'] == 'u' and o in ('-', '<<') and not (o == '-' and a.isdigit() and b.isdigit()): return '(%s) & %s' % (r, mask(t)) if o == '-' else '(%s) & %s' % (r, mask(t))
            if t['k'] == 'u' and o == '+' and any(re.search(r'& %s\)*$' % mask(t), z) and '//' not in z for z in (a, b)): return '(%s) & %s' % (r, mask(t))      # one of the terms may stand for a negative number
            return r
        if t['k'] == 'b': return '%s %s %s' % (par(a), o, par(b))
        raise Exception('arith %s %s' % (o, t))
    def e_bin(self, n):
        o = n[2]; t = T(n[1])
        if o == ',':
            a = self.e(n[3]); return '(%s, %s)[1]' % (a, self.e(n[4]))
        if o in ('&&', '||'):
            a = self.e(n[3]); k = len(self.pre); b = self.e(n[4]); return '%s %s %s' % (parb(a), 'and' if o == '&&' else 'or', parb(b))
        ta, tb = self.typ(n[3]), self.typ(n[4])
        if ta['k'] == 'p' or tb['k'] == 'p' or ta['k'] == 'a':
            if o in ('==', '!='):
                if n[4][0] == 'null' or n[4][0] == 'cast' and n[4][2] == 'NullToPointer': return '%s %s None' % (par(self.e(n[3])), 'is' if o == '==' else 'is not')
                if n[3][0] == 'null' or n[3][0] == 'cast' and n[3][2] == 'NullToPointer': return '%s %s None' % (par(self.e(n[4])), 'is' if o == '==' else 'is not')
                return ('' if o == '==' else 'not ') + '_peq(%s, %s)' % (self.e(n[3]), self.e(n[4]))
            a, b = self.e(n[3]), self.e(n[4])
            if o in ('<', '>', '<=', '>='): return '%s[1] %s %s[1]' % (par(a), o, par(b))
            if o == '-' and ta['k'] == 'p' and tb['k'] == 'p': return '%s[1] - %s[1]' % (par(a), par(b))
            if ta['k'] != 'p': a, b = b, a
            return '_padd(%s, %s)' % (a, b if o == '+' else '-' + par(b))
        a, b = self.e(n[3]), self.e(n[4])
        if o in ('==', '!=', '<', '>', '<=', '>='): return '%s %s %s' % (paro(a, o, 0), o, paro(b, o, 1))
        return self.arith(o, a, b, t, ta, tb)
    def e_cond(self, n):
        c = self.e(n[2]); return '%s if %s else %s' % (parc(self.e(n[3])), parc(c), parc(self.e(n[4])))
    def asg(self, n, stmt):
        o = n[2]; L, R = n[3], n[4]; tl = self.typ(L)
        if o == '=':
            v = self.e(R) if box(tl) else self.val(R)
            l = self.lv(L)
            if not box(tl): v2 = self.assign_obj(l, v, L); return v2 if stmt else self.exprasg(l, v)
            return self.store(l, v) if stmt else self.exprasg(l, v)
        b = self.e(R); l = self.lv(L); op = o[:-1]; ct = T(n[5])
        aug = stmt and op in ('+', '-', '*') and tl == ct and tl['k'] in 'fi'
        if l[0] == 'item' and (':=' in l[1] + l[2] or '(' in l[2] or '(' in l[1]) and not aug:
            q, i = self.t_(), self.t_(); self.pre.append('%s = %s; %s = %s' % (q, l[1], i, l[2])); l = ('item', q, i)
        x = self.read(l)
        if tl['k'] == 'p': v = '_padd(%s, %s)' % (x, b if op == '+' else '-' + par(b))
        else:
            v = self.arith(op, self.conv(x, tl, ct), b, ct, tl, self.typ(R)); v = self.conv(v, ct, tl)
            if aug: return '%s %s= %s' % (x, op, b)
        return self.store(l, v) if stmt else self.exprasg(l, v)
    def assign_obj(self, l, v, L):
        if l[0] == 'name' and L[0] == 'var' and L[2]['id'] not in self.objref and T(L[2]['t'])['k'] != 'r' and (self.outer is None or L[2]['id'] in self.local) and L[2]['id'] not in self.byref: return '%s = %s' % (l[1], v)
        if l[0] in ('item', 'attr'): return self.store(l, v)
        return '_asg(%s, %s)' % (self.read(l), v)
    byref = set(); taken = frozenset()
    def exprasg(self, l, v):
        if l[0] == 'name': return '(%s := %s)' % (l[1], v)
        return '_wr(%s, %s)' % (self.mkref(l), v)
    def e_asg(self, n): return self.asg(n, False)
    def conv(self, x, a, b):
        """conversion between arithmetic types"""
        if a == b: return x
        ka, kb = a['k'], b['k']
        if kb == 'f':
            if ka == 'f': return '_f32(%s)' % x if b['w'] == 32 and a['w'] > 32 else x
            if re.fullmatch(r'-?\d+', x): return x + '.0' if len(x) < 16 else 'float(%s)' % x
            r = 'float(%s)' % x; return '_f32(%s)' % r if b['w'] == 32 and a.get('w', 0) > 24 else r
        if kb in 'iu':
            if ka == 'f': return '_%s%d(%s)' % (kb, b['w'], x)
            if ka == 'b': return 'int(%s)' % x
            if ka not in 'iu': return x
            if kb == ka and b['w'] >= a['w'] or ka == 'u' and b['w'] > a['w']: return x
            if re.fullmatch(r'\d+', x) and int(x) < 2**31: return x
            return '%s & %s' % (par(x), mask(b)) if kb == 'u' else '_s%d(%s)' % (b['w'], x)
        if kb == 'b': return '%s is not None' % par(x) if ka == 'p' or ka == 'c' or ka == 'fn' else '%s != 0' % par(x) if ka != 'b' else x
        return x
    def e_cast(self, n):
        k = n[2]; t = T(n[1]); s = strip(n[4]); x = n[3]
        if k == 'ArrayToPointerDecay': return self.e(x) if x[0] == 'str' else '(%s, 0)' % self.e(x)
        if k == 'NullToPointer': return 'None'
        if k == 'ToVoid': return self.e(x)
        if k in ('IntegralToFloating', 'FloatingToIntegral', 'FloatingCast', 'IntegralCast', 'IntegralToBoolean', 'FloatingToBoolean', 'PointerToBoolean', 'BooleanToSignedIntegral'): return self.conv(self.e(x), s, t)
        if k in ('BitCast', 'DerivedToBase', 'Dynamic', 'BaseToDerived', 'NoOp', 'ToUnion', 'AtomicToNonAtomic', 'NonAtomicToAtomic', 'ConstructorConversion', 'UserDefinedConversion', 'UncheckedDerivedToBase'): return self.e(x)
        notes['cast ' + k] += 1; return self.e(x)
    def e_throw(self, n): return '_throw(%s)' % (self.e(n[2]) if n[2][0] != 'none' else '')
    def e_new(self, n):
        t = T(n[2])
        if n[3][0] != 'none': return '(%s, 0)' % many(zero(t), par(self.e(n[3])), t)
        return '([%s], 0)' % (self.e(n[4]) if n[4][0] != 'none' else zero(t))
    def e_init(self, n):
        t = T(n[1]); it = n[2]
        if t['k'] == 'a' or cname(t) in ('std::initializer_list',) or cname(t) == 'std::array':
            if cname(t) == 'std::array':
                if len(it) == 1 and T(it[0][1])['k'] == 'a': return self.e(it[0])
                if not it: return zero(t)
            a = [self.val(x) for x in it]; m = t.get('n') if t['k'] == 'a' else None
            if isinstance(m, int) and m > len(a):
                el = T(t['to']); z = zero(el)
                return '[%s]' % ', '.join(a) + ' + ' + many(z, str(m - len(a)), el) if a else many(z, str(m), el)
            return '[%s]' % ', '.join(a)
        if box(t): return self.e(it[0]) if it else zero(t)
        if t.get('ours') and 'id' in t:
            c = C[t['id']]; fs = [f for f in c['f']]; bs = c['b']; a = []; names = []
            for f, x in zip(fs, it[len(bs):]):
                if f['drop']: continue
                names.append(fld(f['n'])); a.append(self.val(x))
            return '_agg(\x01c%d\x02(), %r, (%s,))' % (t['id'], tuple(names), ', '.join(a)) if a else '\x01c%d\x02()' % t['id']
        if t.get('drop'): return 'None'
        return '[%s]' % ', '.join(self.val(x) for x in it)
    # ---- objects by value
    def val(self, n):
        return self.e(n)
    def e_ctor(self, n):
        t = T(n[1]); f, a, io = n[2], n[3], n[4]; w = io['w']; N = cname(t)
        if t.get('drop'): return 'None'
        if t['k'] == 'a': return '_cp(%s)' % self.e(a[0]) if a and w == 'copy' else zero(t)
        if box(t) and w in ('copy', 'move'): return self.e(a[0])
        if t.get('lambda'): return self.e(a[0])
        if N in ('std::shared_ptr', 'std::unique_ptr') and a: x = self.e(a[0]); return x if x == 'None' or cname(strip(self.tid(a[0]))) in SMART else self.deref(a[0])
        if w in ('copy', 'move') and a and (f is None or not t.get('ours')):
            x = self.e(a[0]); return '_cp(%s)' % x if w == 'copy' and io['lv'] else x
        if not t.get('ours'): return OV.std_ctor(self, t, N, a, n)
        args = self.args(f, a) if f else []
        if f is None: return '\x01c%d\x02()' % t['id']
        return '\x01k%d\x02(%s)' % (f['id'], ', '.join(args))
    def args(self, f, a):
        r = []
        for x, p, d in zip(a, f['pt'], f['dr']):
            if d: continue
            r.append(self.arg(x, T(p)))
        for x in a[len(f['pt']):]: r.append(self.val(x))
        return r
    def arg(self, x, p):
        if p['k'] == 'r' and not p['c'] and not p.get('rv') and box(T(p['to'])): return self.ref(x)
        if x[0] == 'fun' and 'ext' in x[2]: return self.extname(x[2])
        return self.val(x)
    # ---- calls
    def callours(self, n, raw=False):
        k = n[0]
        if k == 'call': f = n[2]; s = '%s(%s)' % (self.fref(f), ', '.join(self.args(f, n[3])))
        elif k == 'mcall':
            f = n[2]; ob = self.deref(n[3]) if n[5] else self.e(n[3])
            if f.get('static'): s = '%s(%s)' % (self.fref(f), ', '.join(self.args(f, n[4])))
            elif n[3][0] == 'this' and self.o.get('cls') and False: pass
            else: s = '%s.\x01m%d\x02(%s)' % (par(ob), f['id'], ', '.join(self.args(f, n[4])))
        else:
            f = n[3]; a = n[4]
            if 'cls' in f:
                tc = T(f['cls'])
                if tc.get('lambda'): s = '%s(%s)' % (par(self.e(a[0])), ', '.join(self.args(f, a[1:])))
                else: s = '%s.\x01m%d\x02(%s)' % (par(self.e(a[0])), f['id'], ', '.join(self.args(f, a[1:])))
            else: s = '%s(%s)' % (self.fref(f), ', '.join(self.args(f, a)))
        if raw: return s
        r = T(f['ret'])
        if r['k'] == 'r' and not r['c'] and box(strip(f['ret'])): p, q = self.once(s); return '%s[0][%s[1]]' % (p, q)
        return s
    def e_call(self, n):
        f = n[2]
        if 'ext' in f: return OV.std_call(self, f, n[3], n)
        return self.callours(n)
    def e_icall(self, n):
        fn = n[2]
        while fn[0] == 'un' and fn[2] in '*&': fn = fn[3]
        return '%s(%s)' % (par(self.e(fn)), ', '.join(self.val(x) for x in n[3]))
    def e_mcall(self, n):
        f = n[2]
        if 'ext' in f: return OV.std_method(self, f, n)
        return self.callours(n)
    def e_opcall(self, n):
        f = n[3]
        if f and f.get('asg') == 1 and 'ext' not in f or f and f.get('asg') and T(f['cls']).get('ours') and f['asg'] == 1: return self.opcall_asg(n)
        if f and 'ext' in f: return OV.std_op(self, f, n)
        return self.callours(n)
    def cpv(self, x, v=None):
        """value of an argument that C++ copies"""
        v = self.val(x) if v is None else v; k = x[0]
        if box(self.typ(x)) or v.startswith('_cp('): return v
        f = x[3] if k == 'opcall' else x[2] if k in ('call', 'mcall') else None
        if isinstance(f, dict) and f.get('ext') in ('std::move', 'std::forward'): return v
        r = T(f['ret']) if isinstance(f, dict) and 'ret' in f else {}
        return '_cp(%s)' % v if k in ('var', 'mem', 'idx') or k == 'un' and x[2] == '*' or r.get('k') == 'r' and not r.get('rv') else v
    def opcall_asg(self, n):
        a = n[4]; t = self.typ(a[0]); v = self.val(a[1])
        if n[2] == '=': v = self.cpv(a[1], v)
        l = self.lv(a[0])
        if n[2] == '=':
            if box(t): return self.store(l, v)
            return self.assign_obj(l, v, a[0])
        return self.store(l, OV.binary(self, n[2][:-1], self.read(l), v, t, self.typ(a[1])))
    def iterinc(self, n, stmt=False):
        a = n[4]; l = self.lv(a[0]); x = self.read(l); d = '+' if n[2] == '++' else '-'; new = '(%s[0], %s[1] %s 1)' % (x, x, d); pre = n[5]
        if cname(self.typ(a[0])) == 'std::reverse_iterator': new = '(%s[0], %s[1] %s 1)' % (x, x, '-' if d == '+' else '+')
        if stmt: return self.store(l, new)
        if l[0] == 'name': return '(%s := %s)' % (x, new) if pre else '(%s, %s := %s)[0]' % (x, x, new)
        return '_wr(%s, %s)' % (self.mkref(l), new) if pre else '_post(%s, %s)' % (self.mkref(l), new)
    def extname(self, f): return OV.extname(f, unknown)
    def extvar(self, v): unknown['var ' + v['ext']] += 1; return '_' + v['ext'].split('::')[-1]
    # ---- lambdas
    def e_lambda(self, n):
        fs = n[3]
        if not fs: return 'None'
        o = fs[0]; g = Fn(o, self); g.lam = True; name = None
        cap = []
        for c in n[2]:
            if 'v' in c and not c['ref']:
                i = c['v']['id']
                if 'init' in c: x = self.e(c['init']); q = g.nm(i, c['v']['n']); cap.append('%s=%s' % (q, x)); g.boxed.discard(i); g.refs.discard(i)
                elif self.assigned[i] or i in self.boxed:
                    x = self.e(['var', c['v']['t'], c['v']]); g.names.pop(i, None); g.boxed.discard(i); g.refs.discard(i); q = g.nm(i, c['v']['n']); cap.append('%s=%s' % (q, x)); 
        g.capd = cap; lines = g.function('\x03', cap); self.lamn = getattr(self, 'lamn', 0)
        for i in g.nonlocals:
            if i not in self.local and self.outer is not None: self.nonlocals.add(i)
        if len(lines) == 2 and lines[1].startswith('    return ') and ':=' not in lines[1]:
            p = lines[0][6:-2]; return '(lambda %s: %s)' % (p, lines[1][11:]) if p else '(lambda: %s)' % lines[1][11:]
        k = 'f%d' % (len([x for x in self.used if re.fullmatch(r'f\d+', x)]) + 1)
        while k in self.used: k += '_'
        self.used.add(k); self.pre.append('\n'.join([lines[0].replace('\x03', k)] + lines[1:])); return k
    def touch(self, i):
        pass
    # ---- statements
    def block(self, n):
        r = []; items = n[1] if n[0] == 'block' else [n]
        lab = [i for i, s in enumerate(items) if s[0] == 'label']
        if lab:
            L = [items[i][1] for i in lab]
            used = [x for x in L if self.has_goto(items, x)]
            if used and not (len(used) == 1 and used[0] in self.inlabels):
                return self.labelled(items, lab)
        for s in items:
            r += self.s(s)
            if ends(r): break                    # the rest cannot be reached
        return r
    inlabels = {}
    def has_goto(self, n, L):
        z = []
        walk(n, lambda m: z.append(1) if m and m[0] == 'goto' and m[1] == L else None); return bool(z)
    def labelled(self, items, lab):
        """forward jumps to labels of the same block"""
        i = lab[-1]; L = items[i][1]; head = items[:i]; tail = [items[i][2]] + items[i+1:]
        decl = []
        if len(lab) > 1: b = self.labelled(head, lab[:-1])
        else: b = self.block(['block', head])
        r = ['try:'] + ind(b or ['pass']) + ['except _Goto as _g:', '    if _g.args[0] != %r: raise' % L]
        return r + self.block(['block', tail])
    def s_goto(self, n):
        if n[1] in self.inlabels: return self.block(['block', self.inlabels[n[1]]]) + ['break']
        return ['raise _Goto(%r)' % n[1]]
    def s_label(self, n): return self.s(n[2])
    def flush(self, lines):
        r = [x for p in self.pre for x in p.split('\n')]; self.pre = []; return r + lines
    def s(self, n): return getattr(self, 's_' + n[0])(n)
    def s_none(self, n): return []
    def s_unkst(self, n): notes[n[1]] += 1; return ['pass']
    def s_block(self, n): return self.block(n)
    def s_decl(self, n):
        r = []
        for v in n[1]: r += self.decl(v)
        return r
    def decl(self, v):
        t = T(v['t']); i = v['id']
        if v.get('static'): return []
        if t.get('drop') and 'bind' not in v: return []
        if 'bind' in v:
            x = self.nm(i, '_tup'); r = self.flush([]) if False else None; e = self.val(v['init']); r = self.flush(['%s = %s' % (x, e)])
            for j, b in enumerate(v['bind']):
                q = self.nm(b['id'], b['n']); self.names[b['h']] = q
                if t['k'] == 'r' and not t['c'] and box(strip(b['t'])): self.refs.add(b['id']); self.refs.add(b['h']); r.append('%s = (%s, %d)' % (q, x, j))
                else: r.append('%s = %s[%d]' % (q, x, j))
            return r
        x = self.nm(i, v['n'])
        if t['k'] == 'r':
            if 'init' not in v: return []
            if not t['c'] and not t.get('rv') and box(strip(v['t'])): self.refs.add(i); e = self.ref(v['init']); return self.flush(['%s = %s' % (x, e)])
            e = self.val(v['init'])
            return self.flush(['%s = %s' % (x, e)])
        e = self.val(v['init']) if 'init' in v else zero(t)
        if 'init' not in v and i not in self.boxed and box(t) and self.depth == 0 and False: return []
        if i in self.boxed: e = '[%s]' % e
        return self.flush(['%s = %s' % (x, e)])
    def s_expr(self, n):
        n = n[1]; k = n[0]
        if k == 'asg': return self.flush2(self.asg(n, True))
        if k == 'un' and n[2] in ('++', '--', 'p++', 'p--'): return self.flush2(self.incr(n))
        if k == 'bin' and n[2] == ',': return self.s_expr(['expr', n[3]]) + self.s_expr(['expr', n[4]])
        if k == 'cast' and n[2] == 'ToVoid': return self.s_expr(['expr', n[3]])
        if k in ('int', 'flt', 'bool', 'none', 'var', 'null', 'str', 'mem'): return []
        if k == 'throw': return self.flush(['raise ' + self.e(n[2]) if n[2][0] != 'none' else 'raise'])
        if k == 'opcall' and n[3]:
            f = n[3]
            if 'ext' in f and n[2] in ('++', '--') and cname(self.typ(n[4][0])) in ITER: return self.flush2(self.iterinc(n, True))
            if ('ext' in f or f.get('asg') == 1) and n[2] in ('=', '+=', '-=', '*=', '/=') : return self.flush2(OV.std_asg(self, f, n))
        if k == 'cond':
            c = self.e(n[2]); r = self.flush([]); a, b = self.s_expr(['expr', n[3]]), self.s_expr(['expr', n[4]]); return r + ['if %s:' % c] + ind(a or ['pass']) + (['else:'] + ind(b) if b else [])
        e = self.e(n)
        if e is None or e in ('None', '0'): return self.flush([])
        return self.flush2(e)
    def flush2(self, e): return self.flush(e.split('\n') if e else [])
    def s_ret(self, n):
        x = n[1]
        if x[0] == 'none': return ['return self'] if self.o.get('ctor') and self.style == 2 else ['return']
        r = T(self.o['ret'])
        if r['k'] == 'v': return self.s_expr(['expr', x]) + ['return']
        if r['k'] == 'r' and not r['c'] and box(strip(self.o['ret'])): e = self.ref(x)
        else: e = self.val(x)
        if x[0] == 'throw': return self.flush(['raise ' + self.e(x[2])])
        return self.flush(['return ' + e])
    def s_if(self, n):
        r = []
        if n[4][0] != 'none': r += self.s(n[4])
        if n[5]: r += self.decl(n[5])
        c = n[1]
        if c[0] == 'bool' or c[0] == 'int': return r + (self.block(n[2]) if c[2] != '0' else self.block(n[3]))
        e = self.e(c); r = self.flush(r) if self.pre else r; a = self.block(n[2]); b = self.block(n[3])
        if not a and not b: return r + ([e] if '(' in e else [])
        if not a: return r + ['if not %s:' % parb2(e)] + ind(b)
        r += ['if %s:' % e] + ind(a)
        if b:
            if b[0].startswith('if ') and n[3][0] == 'if' and all(x.startswith((' ', 'el')) for x in b[1:]): r += ['el' + b[0]] + b[1:]
            elif ends(a): r += b
            else: r += ['else:'] + ind(b)
        return r
    def mods(self, n):
        s = set()
        def f(m):
            if not m or not isinstance(m[0], str): return
            if m[0] == 'asg' or m[0] == 'un' and m[2] in ('++', '--', 'p++', 'p--', '&'):
                x = m[3]
                if x and x[0] == 'var': s.add(x[2]['id'])
            if m[0] == 'opcall' and m[4] and m[4][0][0] == 'var' and m[2] in ('=', '+=', '-=', '++', '--', '*=', '/='): s.add(m[4][0][2]['id'])
            if m[0] == 'mcall' and m[3][0] == 'var' and m[2]['n'] in ('push_back', 'resize', 'clear', 'pop_back', 'erase', 'insert', 'emplace_back', 'assign'): s.add(m[3][2]['id'])
            if m[0] in ('mcall', 'opcall', 'call') : 
                fr = m[2] if m[0] != 'opcall' else m[3]; a = m[4] if m[0] != 'call' else m[3]
                if fr:
                    a2 = a[1:] if m[0] == 'opcall' and len(a) == len(fr['pt']) + 1 else a
                    for x, p in zip(a2, fr['pt']):
                        p = T(p)
                        if x[0] == 'var' and p['k'] == 'r' and not p['c'] and not p.get('rv'): s.add(x[2]['id'])
            if m[0] == 'lambda': s.add('lambda')
        walk(n, f); return s
    def inv(self, n, m):
        """expression whose value does not change inside the loop"""
        if n[0] in ('int', 'flt', 'bool'): return True
        if n[0] == 'var': return n[2]['id'] not in m and n[2]['id'] not in self.boxed and n[2]['id'] not in self.refs and not n[2].get('g')
        if n[0] == 'cast' and n[2] in ('IntegralCast', 'NoOp', 'IntegralToFloating'): return self.inv(n[3], m)
        if n[0] == 'bin' and n[2] in '+-*/': return self.inv(n[3], m) and self.inv(n[4], m)
        if n[0] == 'mcall' and n[2]['n'] == 'size' and 'ext' in n[2]: return n[3][0] == 'var' and n[3][2]['id'] not in m and n[3][2]['id'] not in self.refs
        return False
    def s_for(self, n):
        r = []; I, c, inc, body = n[1:5]
        if I[0] == 'decl' and len(I[1]) == 1 and c[0] == 'bin' and inc[0] == 'un' and 'init' in I[1][0]:
            v = I[1][0]; t = T(v['t']); i = v['id']; m = self.mods(body); x = c[3]
            while x[0] == 'cast' and x[2] in ('IntegralCast', 'NoOp'): x = x[3]
            if t['k'] in 'iu' and x[0] == 'var' and x[2]['id'] == i and inc[3][0] == 'var' and inc[3][2]['id'] == i and i not in m and i not in self.boxed and self.inv(c[4], m) and ('lambda' not in m) and T(c[4][1])['k'] in 'iu':
                a = self.e(v['init']); b = self.e(c[4]); up = '+' in inc[2]; o = c[2]
                if up and o in ('<', '!=') : R = 'range(%s)' % b if a == '0' else 'range(%s, %s)' % (a, b)
                elif up and o == '<=': R = 'range(%s, %s)' % (a, plus1(b))
                elif not up and o in ('>', '!=') and t['k'] == 'i' or not up and o == '>' : R = 'range(%s, %s, -1)' % (a, b)
                elif not up and o == '>=' and t['k'] == 'i': R = 'range(%s, %s - 1, -1)' % (a, paro(b, '-', 0))
                else: R = None
                if R:
                    x = self.nm(i, v['n']); r = self.flush([]); self.cont.append(None); self.brk.append(1); b = self.block(body); self.cont.pop(); self.brk.pop()
                    return r + ['for %s in %s:' % (x, R)] + ind(b or ['pass'])
        if I[0] != 'none': r += self.s(I)
        incs = self.s_expr(['expr', inc]) if inc[0] != 'none' else []
        return r + self.loop(c, body, incs)
    cont = []; brk = []
    def loop(self, c, body, incs):
        e = self.e(c) if c[0] != 'none' else 'True'; p = self.pre; self.pre = []
        self.cont.append(incs); b = self.block(body); self.cont.pop()
        if not ends(b): b = b + incs
        if p: return ['while True:'] + ind([y for x in p for y in x.split('\n')] + ['if not %s: break' % parb2(e)] + b)
        return ['while %s:' % e] + ind(b or ['pass'])
    def s_while(self, n): return self.loop(n[1], n[2], [])
    def s_do(self, n):
        c = n[1]
        e = self.e(c); p = [y for x in self.pre for y in x.split('\n')]; self.pre = []
        if c[0] == 'bool' and c[2] == '0':
            hb = []; walk(n[2], lambda m: hb.append(1) if m and m[0] in ('break', 'continue') else None)
            if not hb: return self.block(n[2])
            self.cont.append(['break']); b = self.block(n[2]); self.cont.pop(); return ['while True:'] + ind(b + ([] if ends(b) else ['break']))
        self.cont.append(p + ['if not %s: break' % parb2(e)]); b = self.block(n[2]); self.cont.pop()
        return ['while True:'] + ind(b + ([] if ends(b) else p + (['if not %s: break' % parb2(e)] if e != 'True' else [])))
    def s_break(self, n): return ['break']
    def s_continue(self, n): return list(self.cont[-1] or []) + ['continue']
    def s_range(self, n):
        v, e, body = n[1], n[2], n[3]; t = T(v['t']); x = self.nm(v['id'], v['n']); c = self.e(e); r = self.flush([])
        if self.typ(e).get('ours'): c = '%s.d' % par(c) if cname(self.typ(e)).startswith('Eigen') else '%s.begin()[0]' % par(c)
        el = strip(v['t'])
        self.cont.append(None)
        if t['k'] == 'r' and not t['c'] and not t.get('rv') and box(el) or t.get('rv') and box(el) and v['id'] in self.mods(body):
            self.refs.add(v['id']); q = self.t_(); w, q2 = self.once(c); b = self.block(body); self.cont.pop()
            k = self.t_(); return r + ['%s = %s' % (q, c), 'for %s in range(len(%s)):' % (k, q)] + ind(['%s = (%s, %s)' % (x, q, k)] + b)
        pre = []
        if v['id'] in self.boxed: pre = ['%s = [%s]' % (x, x)]
        elif t['k'] != 'r' and not box(el): pre = ['%s = _cp(%s)' % (x, x)]
        b = self.block(body); self.cont.pop()
        if 'bind' in v:
            for j, y in enumerate(v['bind']): q = self.nm(y['id'], y['n']); pre.append('%s = %s[%d]' % (q, x, j))
            self.cont.append(None); b = self.block(body); self.cont.pop()
        return r + ['for %s in %s:' % (x, c)] + ind(pre + b or ['pass'])
    def s_switch(self, n):
        e = self.e(n[1]); r = self.flush([]); items = n[2][1] if n[2][0] == 'block' else [n[2]]; groups = []; q = None
        def unwrap(s, labels):
            while s[0] in ('case', 'default'):
                labels.append(self.e(s[1]) if s[0] == 'case' else None); s = s[2] if s[0] == 'case' else s[1]
            return s
        for s in items:
            if s[0] in ('case', 'default'):
                L = []; s = unwrap(s, L)
                if groups and not groups[-1][1]: groups[-1][0].extend(L); groups[-1][1].append(s)
                else: groups.append([L, [s]])
            else: groups[-1][1].append(s)
        if not re.fullmatch(r'\w+', e): q = self.t_(); r.append('%s = %s' % (q, e)); e = q
        nested = False
        def tail(i):
            """statements executed from case i on, up to the break"""
            out = []
            for g in groups[i:]:
                for s in g[1]:
                    if s[0] == 'break': return out, True
                    if s[0] == 'block' and s[1] and s[1][-1][0] == 'break': return out + s[1][:-1], True
                    out.append(s)
                    if s[0] in ('ret', 'continue', 'goto') or s[0] == 'block' and s[1] and s[1][-1][0] in ('ret', 'continue', 'goto') or s[0] == 'expr' and s[1][0] == 'throw': return out, True
            return out, True
        def hasbreak(n):
            """a break that leaves the switch from inside another statement"""
            if not isinstance(n, list) or not n: return False
            if n[0] == 'break': return True
            if n[0] in ('for', 'while', 'do', 'range', 'switch', 'lambda'): return False
            return any(hasbreak(x) for x in n if isinstance(x, list))
        bodies = []; wrap = False; dflt = None
        for i, g in enumerate(groups):
            t, _ = tail(i); wrap = wrap or any(hasbreak(s) for s in t) or any(self.has_goto(s, L) for s in t for L in self.inlabels)
            bodies.append((g[0], t))
        out = []; first = True; de = None
        if wrap: self.cont.append(['_cont = True', 'break']) if self.cont and self.has(items, 'continue') else self.cont.append(None)
        for L, t in bodies:
            b = self.block(['block', t]) or ['pass']
            if None in L: de = b; L = [x for x in L if x is not None]
            if L and not (de is b): out += ['%s %s:' % ('if' if first else 'elif', '%s == %s' % (e, L[0]) if len(L) == 1 else '%s in (%s)' % (e, ', '.join(L)))] + ind(b); first = False
        if de: out += (['else:'] + ind(de)) if not first else de
        if wrap:
            self.cont.pop()
            if self.cont and self.has(items, 'continue'): return r + ['_cont = False', 'while True:'] + ind(out + ['break']) + ['if _cont:'] + ind(list(self.cont[-1] or []) + ['continue'])
            return r + ['while True:'] + ind(out + ['break'])
        return r + out
    def has(self, n, k):
        z = []; walk(n, lambda m: z.append(1) if m and m[0] == k else None); return bool(z)
    def s_case(self, n): return self.s(n[2])
    def s_default(self, n): return self.s(n[1])
    def s_try(self, n):
        r = ['try:'] + ind(self.block(n[1]) or ['pass'])
        for t, v, b in n[2]:
            if t is None: r.append('except Exception:')
            else:
                c = OV.exc(cname(strip(t))); x = self.nm(v['id'], v['n']) if v and v['n'] else None; r.append('except %s%s:' % (c, ' as ' + x if x else ''))
            r += ind(self.block(b) or ['pass'])
        return r
    # ---- whole function
    def params(self):
        r = []; start = []
        for p in self.o['p']:
            if p['drop']: self.names[p['id']] = 'None'; continue
            x = self.nm(p['id'], p['n']); r.append(x); t = T(p['t'])
            if t['k'] == 'r' and not t['c'] and not t.get('rv') and box(strip(p['t'])): self.refs.add(p['id'])
            elif p['id'] in self.boxed: start.append('%s = [%s]' % (x, x))
        return r, start
    def function(self, name, extra=(), method=False):
        o = self.o; self.taken = globnames([o.get('inits', []), o['body']]) | (self.outer.taken if self.outer else set()); self.analyse([o.get('inits', []), o['body']]); saved = Fn.cont; Fn.cont = []
        self.inlabels = {'calculate_real': self.findlabel(o['body'], 'calculate_real')} if self.has_goto(o['body'], 'calculate_real') else {}
        ps, start = self.params(); b = []
        if o.get('ctor'): b += self.inits()
        b += self.block(o['body']); Fn.cont = saved
        if o.get('ctor'): b = [x for x in b if x]; 
        nl = self.nonlocal_names(b)
        if nl: b = ['nonlocal ' + ', '.join(nl)] + b
        if o.get('ctor') and self.style == 2: b.append('return self')
        return ['def %s(%s):' % (name, ', '.join((['self'] if method else []) + ps + list(extra)))] + ind((start + b if not nl else b[:1] + start + b[1:]) or ['pass'])
    style = 1
    def findlabel(self, n, L):
        z = []
        def f(m):
            if m and m[0] == 'block':
                for i, s in enumerate(m[1]):
                    if s[0] == 'label' and s[1] == L: z.append([s[2]] + m[1][i+1:])
        walk(n, f); return z[0]
    def nonlocal_names(self, b):
        if self.outer is None: return []
        mine = {self.names[i] for i in self.local if i in self.names}; own = {p.split('=')[0] for p in getattr(self, 'capd', [])}; r = []; txt = '\n'.join(b)
        up = {x for i, x in self.outer.names.items()} - mine - own
        for x in sorted(up):
            if x.isidentifier() and (re.search(r'(?m)^\s*(?:for )?%s (?:[-+*]?=|in) ' % re.escape(x), txt) or re.search(r'\b%s := ' % re.escape(x), txt)): r.append(x)
        return r
    def inits(self):
        o = self.o; c = C[o['cls']]; r = []; done = set()
        for q in o['inits']:
            if 'd' in q: e = self.e(q['e']); return self.flush([e.replace('\x01k', 'self.\x01i', 1)])
            if 'b' in q:
                t = T(q['b'])
                if t.get('drop') or not t.get('ours'): continue
                e = self.e(q['e'])
                if e.startswith('\x01k'): r += self.flush(['\x01c%d\x02.' % t['id'] + e.replace('\x01k', '\x01i', 1).replace('(', '(self, ' if not re.match(r'[^(]*\(\)', e) else '(self', 1)])
                elif e.startswith('\x01c'): r += self.flush(['\x01c%d\x02.__init__(self)' % t['id']])
                continue
            f = next((f for f in c['f'] if f['n'] == q['m']), None); done.add(q['m'])
            if f and f['drop']: continue
            t = T(q['t'])
            if t['k'] == 'r' and not t['c'] and box(strip(q['t'])): e = self.ref(q['e'])
            else: e = self.val(q['e'])
            if e == 'None' and not (t['k'] in 'pc'): e = zero(t)
            r += self.flush(['self.%s = %s' % (fld(q['m']), e)])
        for f in c['f']:
            if f['n'] not in done and not f['drop'] and f['n']: r.append('self.%s = %s' % (fld(f['n']), zero(T(f['t']))))
        return r
def strip_ptr(t):
    if t['k'] == 'p': return strip(t['to'])
    if cname(t) in ITER + SMART: 
        a = t.get('ta', []); u = T(a[0]['t']) if a and isinstance(a[0], dict) else t
        return strip_ptr(u) if u['k'] == 'p' else u
    return t
def fld(n): return n + '_' if keyword.iskeyword(n) else n or '_f'
def balanced(s):
    d = 0
    for c in s:
        if c in '([': d += 1
        elif c in ')]':
            d -= 1
            if d < 0: return False
        elif c == ',' and d == 0: return False
    return d == 0
def mask(t): return {8: '0xff', 16: '0xffff', 32: '0xffffffff', 64: '0xffffffffffffffff', 128: '0xffffffffffffffffffffffffffffffff'}[t['w']]
def top(s):
    """operators at nesting level zero"""
    d = 0; r = set(); i = 0; q = None
    while i < len(s):
        c = s[i]
        if q:
            if c == '\\': i += 1
            elif c == q: q = None
        elif c in '\'"': q = c
        elif c in '([{': d += 1
        elif c in ')]}': d -= 1
        elif d == 0 and c == ' ':
            m = re.match(r' (if|else|and|or|not|is|in|<=|>=|==|!=|<|>|\+|-|\*|%|&|\||\^|<<|>>|:=) ', s[i:])
            if m: r.add(m.group(1)); i += len(m.group(1))
        elif d == 0 and c == '/': r.add('/')
        i += 1
    if s.startswith('not '): r.add('not')
    if s.startswith('-') or s.startswith('~'): r.add('neg')
    if s.startswith('(lambda'): pass
    return r
PR = {'if': 0, 'else': 0, ':=': 0, 'or': 1, 'and': 2, 'not': 3, 'is': 4, 'in': 4, '<': 4, '>': 4, '<=': 4, '>=': 4, '==': 4, '!=': 4, '|': 5, '^': 6, '&': 7, '<<': 8, '>>': 8, '+': 9, '-': 9, '*': 10, '/': 10, '%': 10, '//': 10, 'neg': 11}
def paro(s, o, right):
    p = min([PR[x] for x in top(s)] + [99]); q = PR[o]
    return s if p > q or p == q and not right and q != 4 else '(' + s + ')'
def parb(s): return s if min([PR[x] for x in top(s)] + [99]) >= 3 else '(' + s + ')'
def parb2(s): return s if min([PR[x] for x in top(s)] + [99]) >= 4 else '(' + s + ')'
def parc(s): return s if min([PR[x] for x in top(s)] + [99]) >= 1 else '(' + s + ')'
def plus1(b): return str(int(b) + 1) if re.fullmatch(r'\d+', b) else b[:-4] if b.endswith(' - 1') and '(' not in b else paro(b, '+', 0) + ' + 1'
def unmask(s):
    """an index needs no reduction modulo 2**64"""
    m = re.fullmatch(r'(.*) & 0xf+', s)
    if m and top(m.group(1)) <= set('+-*/%') | {'//'}: s = m.group(1); return s[1:-1] if s[0] == '(' and balanced2(s[1:-1]) else s
    return s
def chain(l):
    """x = (y := (z := v)) is written x = y = z = v"""
    while True:
        m = re.fullmatch(r'(\s*(?:\w+ = )+)\((\w+) := (.*)\)', l)
        if not m or not balanced2(m.group(3)): return l
        l = m.group(1) + m.group(2) + ' = ' + m.group(3)
def balanced2(s):
    d = 0
    for c in s:
        d += (c in '([') - (c in ')]')
        if d < 0: return False
    return d == 0
def ind(l): return ['    ' + x for x in l]
def ends(l): return bool(l) and re.match(r'(return\b|raise\b|break$|continue$)', l[-1]) is not None
# ------------------------------------------------------------------ entities
E = {}   # key -> dict(text, name, file)
def rel(f):
    if '/include/boost/math/' in f: return f.split('/include/boost/math/')[1].rsplit('.', 1)[0]
    return 'api'
def base(o):
    n = o['n']
    if o.get('op'): return 'op_' + OPN.get(o['op'], 'x')
    if n.startswith('operator'): return 'convert'
    n = re.sub(r'\W', '_', n); return n + '_' if n in BUILT else n
fails = {}
for i, o in F.items():
    if o['q'] in OV.FUNCS: E['f%d' % i] = dict(text=[], over=OV.FUNCS[o['q']], file='', kind='o', base=o['n'], o=o); continue
    c = C.get(o.get('cls')); g = Fn(o)
    if o.get('ctor'):
        L = {x['id'] for x in ctors[o['cls']]}; g.style = 1 if len(L) == 1 and o['cls'] not in needdef else 2
    method = 'cls' in o and not o['static']
    try: t = g.function('\x04', method=method)
    except Exception as ex:
        import traceback
        fails[o['q'] + ' ' + rel(o['file']) + ':%d' % o['line']] = traceback.format_exc()[-600:]; t = ['def \x04(*a):', "    raise NotImplementedError(%r)" % o['q']]
    E['f%d' % i] = dict(text=t, file=rel(o['file']), kind='m' if method else 'f', base=base(o) if not o.get('static') else (o['cn'] + '_' + base(o)), o=o, cls=o.get('cls') if method else None, line=o['line'])
for i, o in V.items():
    v = o['v']; g = Fn({'p': [], 'ret': 0}); t = T(v['t']); e = None
    try: e = g.val(v['init']) if 'init' in v else zero(t)
    except Exception as ex: import traceback; fails['var ' + v['n']] = traceback.format_exc()[-500:]; e = 'None'
    b = i in assigned_g and box(strip(v['t'])); lazy = '\x01' in e or '(' in e and not re.fullmatch(r'[\[\](), \d.e+*-]*', e) or g.pre
    E['v%d' % i] = dict(text=[y for x in g.pre for y in x.split('\n')] + ['\x04 = ' + ('[%s]' % e if b else e)], file=rel(o['file']), kind='v', base=re.sub(r'\W', '_', v['n']), lazy=bool(lazy), init='[%s]' % e if b else e, pre=[y for x in g.pre for y in x.split('\n')])
for i, o in C.items():
    g = Fn({'p': [], 'ret': 0}); L = {x['id'] for x in ctors[i]}; bs = []; r = []; sh = []
    for b in o['b']:
        t = T(b)
        if t.get('ours') and 'id' in t and not t.get('drop'): bs.append('\x01c%d\x02' % t['id'])
    for f in o['f']:
        t = T(f['t'])
        if t['k'] in 'pr' or cname(t) in SMART or cname(t).startswith('std::function') or t.get('lambda'): sh.append(fld(f['n']))
    if len(L) != 1 or i in needdef:
        for b in o['b']:
            t = T(b)
            if 'id' in t and t.get('ours') and not t.get('drop'):
                if len(ctors[t['id']]) != 1 or t['id'] in needdef: r.append('\x01c%d\x02.__init__(self)' % t['id'])
        for f in o['f']:
            if f['drop'] or not f['n']: continue
            e = g.val(f['init']) if f['init'] else zero(T(f['t'])); r.append('self.%s = %s' % (fld(f['n']), e))
        r = ['def __init__(self):'] + ind(r or ['pass'])
    E['c%d' % i] = dict(text=['class \x04(%s):' % ', '.join(bs)] + (['    _shared = %r' % (tuple(sh),)] if sh else []) + ind(r), file=rel(o['file']), kind='c', base=re.sub(r'\W', '_', o['n']), o=o, bases=bs)
# ------------------------------------------------------------------ equal instantiations are written once
REF = re.compile('\x01([fcvkmi])(\\d+)\x02')
def ent(k, i): return ('c' if k == 'c' else 'v' if k == 'v' else 'f') + i
for k, e in E.items():
    if e['kind'] == 'c': e['line'] = e['o'].get('line'); e['ops'] = []
for k, e in E.items():
    if e['kind'] == 'm' and e['o'].get('op') == '()' and 'c%d' % e['cls'] in E: E['c%d' % e['cls']]['ops'].append(k)
    if e['kind'] == 'm' and e['o'].get('ctor') and 'c%d' % e['cls'] in E and len(ctors[e['cls']]) == 1: E['c%d' % e['cls']]['ops'].append(k)
cls = {k: (e['kind'], e['file'], e['base'], e.get('line'), len(e['text'])) for k, e in E.items()}
num = {}; cls = {k: num.setdefault(v, len(num)) for k, v in cls.items()}
while True:
    new = {}; num = {}
    for k, e in E.items():
        s = REF.sub(lambda m: '<%s%d>' % (m.group(1), cls.get(ent(m.group(1), m.group(2)), -1)), '\n'.join(e['text']))
        sig = (cls[k], s, cls['c%d' % e['cls']] if e.get('cls') else tuple(sorted(cls[x] for x in e['ops'])) if e['kind'] == 'c' else None); new[k] = num.setdefault(sig, len(num))
    if len(num) == len(set(cls.values())): break
    cls = new
rep = {}
for k in E: rep.setdefault(cls[k], k)
R = lambda k: rep[cls[k]]
# reachability from the public functions
names = collections.Counter(); final = {}; order = []; seen = set()
def visit(k):
    st = [k]
    while st:
        k = R(st.pop())
        if k in seen: continue
        seen.add(k); order.append(k); e = E[k]
        for m in REF.finditer('\n'.join(e['text'])): st.append(ent(m.group(1), m.group(2)))
        if e.get('cls'): st.append('c%d' % e['cls'])
        if e['kind'] == 'm' and e['o'].get('over'): pass
for k, e in E.items():
    if e['file'] == 'api' and e['kind'] == 'f' and e['o']['q'].startswith('drv::boost_'): visit(k)
for k, e in E.items():
    if e['kind'] == 'm' and (e['o'].get('op') == '()' and not C[e['cls']]['f'] and not C[e['cls']]['b'] or e['o'].get('over') or any(x.get('over') == e['o']['id'] for x in F.values())) and R('c%d' % e['cls']) in seen: visit(k)
order.sort(key=lambda k: (E[k]['file'], E[k].get('line', 0), int(k[1:])))
bycls = collections.defaultdict(list); dup = collections.Counter(E[k]['base'] for k in order if E[k]['kind'] in 'fvc')
def tag(k):
    """class of the first argument, used to tell overloaded functions apart"""
    o = E[k].get('o')
    if E[k]['kind'] != 'f' or not o or not o['p']: return ''
    t = strip(o['p'][0]['t'])
    if t['k'] != 'c' or not t.get('ours') or t.get('lambda'): return ''
    n = t['n'].split('::')[-1]; c = ''
    if n.startswith('complemented') and t.get('ta') and isinstance(t['ta'][0], dict): c = '_complement'; n = T(t['ta'][0]['t']).get('n', '').split('::')[-1]
    return '_' + n.replace('_distribution', '') + c if n.endswith('_distribution') else ''
for k in order:
    e = E[k]
    if e['kind'] == 'o': final[k] = e['over']; continue
    if e['kind'] == 'm': bycls[R('c%d' % e['cls'])].append(k); continue
    b = e['base'] + (tag(k) if dup[e['base']] > 1 else ''); names[b] += 1; final[k] = b if names[b] == 1 else '%s_%d' % (b, names[b])
root = lambda k: k
for c, ms in bycls.items():
    cnt = collections.Counter(); over = {}
    for k in ms:
        o = E[k]['o']; b = '__call__' if o.get('op') == '()' else E[k]['base']
        if o.get('ctor'):
            one = len(ctors[o['cls']]) == 1 and o['cls'] not in needdef; b = '__init__' if one else 'init'
            if not one: cnt[b] += 1; final[k] = b if cnt[b] == 1 else '%s_%d' % (b, cnt[b])
            else: final[k] = b
            continue
        if o.get('over') or E[k].get('virtual'): final[k] = b; cnt[b] += 1; continue
        cnt[b] += 1; final[k] = b if cnt[b] == 1 else ('call' if b == '__call__' else b) + '_%d' % cnt[b]
# ------------------------------------------------------------------ files
def text(k, lines):
    def f(m):
        a, i = m.groups(); q = R(ent(a, i)); need.add(q)
        if a == 'k':
            o = E[q]['o']; c = R('c%d' % o['cls']); need.add(c); return final[c] if final[q] == '__init__' else '%s().%s' % (final[c], final[q])
        if a == 'v' and E[q]['lazy']: return final[q] + '()'
        return final[q]
    return REF.sub(f, '\n'.join(lines))
mods = collections.defaultdict(list)
for k in order:
    if E[k]['kind'] in 'fvc': mods[E[k]['file']].append(k)
os.makedirs(OUT, exist_ok=True)
def header(f):
    p = '%s/boost/math/%s.hpp' % (INC, f); c = []
    if os.path.exists(p):
        for l in open(p, errors='replace').read().split('\n')[:60]:
            m = re.match(r'\s*(?://+|\*|/\*)?\s*((?:\(C\) )?Copyright.*|.*\(c\).*copyright.*)', l, re.I)
            if m: c.append(m.group(1).strip(' */'))
    return c
total = 0; GEN = {}
def topo(ks):
    done = []; s = set()
    def go(k):
        if k in s: return
        s.add(k)
        for b in E[k].get('bases', []):
            q = R(ent(*REF.match(b).groups()))
            if q in ks: go(q)
        done.append(k)
    for k in ks: go(k)
    return done
allfiles = sorted(mods)
for f in allfiles:
    need = set(); body = []; ks = topo(mods[f]); basesneed = set()
    for k in ks:
        e = E[k]
        if e['kind'] == 'f':
            keep = need; need = set(); tx = text(k, e['text']).replace('\x04', final[k]); total += 1; loc = collections.defaultdict(set)
            for q in list(need):
                g = E[q]['file']
                if E[q]['kind'] in 'fvc' and g != f and (f == 'api' or f.startswith('distributions/detail/') and g.startswith('distributions/') and 'detail' not in g): loc[g].add(final[q]); need.discard(q)
            if loc: a, b = tx.split('\n', 1); tx = '\n'.join([a] + ['    from %s%s import %s' % ('.'*(f.count('/') + 1), g.replace('/', '.'), ', '.join(sorted(n))) for g, n in sorted(loc.items())] + [b])
            need |= keep; body.append(tx)
        elif e['kind'] == 'v':
            if e['lazy']: n = final[k]; body.append(text(k, ['_%s = None' % n, 'def %s():' % n, '    global _%s' % n, '    if _%s is None:' % n] + ind(ind(e['pre'])) + ['        _%s = %s' % (n, e['init']), '    return _%s' % n]))
            else: body.append(text(k, e['text']).replace('\x04', final[k]))
        else:
            for b in e['bases']: q = R(ent(*REF.match(b).groups())); basesneed.add(q)
            t = [text(k, e['text']).replace('\x04', final[k])]
            for m in bycls.get(k, []): t.append('\n'.join(ind(text(m, E[m]['text']).replace('\x04', final[m]).split('\n')))); total += 1
            if len(t) == 1 and t[0].count('\n') == 0: t[0] += '\n    pass'
            body.append('\n'.join(t))
    imp = collections.defaultdict(set); ov = set(); early = collections.defaultdict(set); depth = f.count('/') + 1
    def modref(g):
        return '.'*depth + g.replace('/', '.')
    for q in need | basesneed:
        e = E[q]
        if e['kind'] == 'o': ov.add(e['over'])
        elif e['kind'] in 'fvc' and e['file'] != f: (early if q in basesneed else imp)[e['file']].add(final[q])
    GEN[f] = (body, imp, ov, early, depth)
for f, (body, imp, ov, early, depth) in GEN.items():
    p = '%s/%s.py' % (OUT, f); os.makedirs(os.path.dirname(p), exist_ok=True); c = header(f)
    d = '"""%s\n\n%sTranslated from boost/math/%s.hpp of Boost 1.93.0.\nDistributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""\n' % (f.split('/')[-1], ''.join(x + '\n' for x in c) + ('\n' if c else ''), f) if f != 'api' else '"""Entry points of the translated Boost.Math library, used by the forms and by the calculator.  MIT License."""\n'
    dots = '.'*depth
    o = [d, 'from %s_rt import *' % dots]
    if ov: o.append('from %s_own import %s' % (dots, ', '.join(sorted(ov))))
    for g, n in sorted(early.items()): o.append('from %s%s import %s' % (dots, g.replace('/', '.'), ', '.join(sorted(n))))
    o.append(''); o += body
    if imp: o.append('\n# names of other modules; imported last because the modules refer to each other')
    for g, n in sorted(imp.items()):
        s = ', '.join(sorted(n)); o.append('from %s%s import %s' % (dots, g.replace('/', '.'), s))
    src = ('\n'.join(o) + '\n').replace('.__call__(', '(')
    src = '\n'.join(chain(l) for l in src.split('\n'))
    try: compile(src, p, 'exec')
    except SyntaxError as ex: print('SYNTAX', p, ex.lineno, ex.msg, src.split('\n')[ex.lineno-1][:200])
    open(p, 'w', encoding='utf-8').write(src)
dirs = {''} | {'/'.join(f.split('/')[:i]) for f in allfiles for i in range(1, f.count('/') + 1)}
for d in dirs: open('%s/%s/__init__.py' % (OUT, d), 'w').write('')
json.dump({final[k]: E[k]['file'].replace('/', '.') for k in order if E[k]['kind'] in 'fc'}, open(OUT + '/../index.json', 'w'))
print(len(F), 'instantiations;', total, 'functions in', len(mods), 'modules;', sum(E[k]['kind'] == 'c' for k in order), 'classes')
for k, v in list(fails.items())[:int(os.environ.get('NF', 12))]: print('FAIL', k, v.strip().split('\n')[-1], '|', v.strip().split('\n')[-3][-110:] if len(v.strip().split('\n')) > 2 else '')
print(len(fails), 'failures'); print('notes', dict(notes)); print('unknown', dict(unknown.most_common(80)))
