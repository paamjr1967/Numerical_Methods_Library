"""Safe parser for user-typed mathematics.

Text typed by the user (or produced by the equation editor) is parsed into an
abstract syntax tree, checked against a whitelist and only then compiled into a
Python function.  Names are case-insensitive, arrays use one-based subscripts.
"""
import ast, builtins, math, cmath, re, html, importlib

MAXLEN = 6000
KIT = globals().get('__kit__')      # set when this module is loaded for a numerical type other than binary64 (see precision.py)
def _c(real, cplx):
    def f(x):
        if isinstance(x, complex): return cplx(x)
        try: return real(x)
        except ValueError:
            raise ValueError('argument outside the real domain of %s: %r' % (getattr(real, '__name__', 'function'), x))
    return f
def _exp(x):
    if isinstance(x, complex): return cmath.exp(x)
    try: return math.exp(x)
    except OverflowError: return math.inf
def _pow(a, b):
    if type(a) is int and type(b) is int and b < 0: a = float(a)
    try: r = a**b
    except OverflowError:
        if KIT is None or isinstance(a, complex) or isinstance(b, complex): raise
        return -math.inf if a < 0 and b % 2 == 1 else math.inf             # the narrow types reach their limits in ordinary calculations
    if isinstance(r, complex) and not isinstance(a, complex) and not isinstance(b, complex): raise ValueError('negative base with a fractional exponent')
    return r
FUN = {k: _c(getattr(math, k), getattr(cmath, k)) for k in 'sin cos tan asin acos atan sinh cosh tanh asinh acosh atanh sqrt log10'.split()}
FUN.update(ln=_c(math.log, cmath.log), exp=_exp, abs=abs, gamma=math.gamma, lgamma=math.lgamma, erf=math.erf, erfc=math.erfc,
           floor=math.floor, ceil=math.ceil, atan2=math.atan2, hypot=math.hypot, min=min, max=max, int=int, float=float, round=round,
           sign=lambda x: (x > 0) - (x < 0), step=lambda x: 1.0 if x >= 0 else 0.0, sec=lambda x: 1/math.cos(x), csc=lambda x: 1/math.sin(x),
           cot=lambda x: 1/math.tan(x), cbrt=lambda x: math.copysign(abs(x)**(1/3), x), log2=math.log2, mod=math.fmod, factorial=lambda n: math.gamma(n + 1),
           comb=math.comb, perm=math.perm, deg=math.degrees, rad=math.radians, re=lambda z: complex(z).real, im=lambda z: complex(z).imag, arg=lambda z: cmath.phase(z),
           conj=lambda z: complex(z).conjugate(), complex=complex)
def _ieee(f):
    """overflow gives infinity and division by zero gives infinity or NaN, as in compiled programs"""
    def h(*v):
        try: return f(*v)
        except OverflowError: return math.inf
        except ZeroDivisionError: return math.nan
    return h
def _pow_ieee(a, b):
    try: return _pow(a, b)
    except OverflowError: return complex(math.inf, math.nan) if isinstance(a, complex) or isinstance(b, complex) else -math.inf if a < 0 and b % 2 == 1 else math.inf
    except ZeroDivisionError: return math.inf
def _div_ieee(a, b):
    try: return a/b
    except ZeroDivisionError: return complex(math.nan, math.nan) if isinstance(a, complex) or isinstance(b, complex) else math.nan if a == 0 or a != a else math.copysign(math.inf, a)*math.copysign(1.0, b)
    except OverflowError: return math.inf
def _log(x, b=None): return FUN['ln'](x) if b is None else FUN['ln'](x)/FUN['ln'](b)
FUN['log'] = _log
CON = {'pi': math.pi, 'e': math.e, 'inf': math.inf, 'euler': 0.5772156649015329}
OKB = (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.Mod, ast.FloorDiv)
CATALOG = None; MORE = None   # set by the engine: allows library functions inside expressions

class ExpressionError(ValueError): pass

def normalise(s):
    for a, b in (('^', '**'), ('π', 'pi'), ('−', '-'), ('×', '*'), ('·', '*'), ('÷', '/'), ('²', '**2'), ('³', '**3'), ('√', 'sqrt'), ('≤', '<='), ('≥', '>='), ('≠', '!='), ('\u00a0', ' ')): s = s.replace(a, b)
    # implied products: 2x, 2(x), )(, )x
    s = re.sub(r'(?<![\w.])((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)(?=[A-Za-z_(])(?!j\b|[eE][+-]?\d)', r'\1*', s)
    s = re.sub(r'\)\s*(?=[\w(])(?!\s*(?:if|else|and|or|for|in)\b)', ')*', s)
    return s

def _bad(n, why='Unsupported syntax'): raise ExpressionError('%s: %s' % (why, ast.unparse(n) if hasattr(n, 'lineno') else type(n).__name__))

class _Check(ast.NodeTransformer):
    def __init__(self, names, arrays, ieee=False, src=''): self.src = src; self.values = {}; self.ieee = ieee; self.names = set(names); self.arrays = set(arrays); self.assigned = set(); self.lib = {}
    def visit_Constant(self, n):
        if type(n.value) in (int, builtins.float, builtins.complex, bool): return n if KIT is None or type(n.value) in (int, bool) else self._typed(n)
        _bad(n, 'Only numbers are allowed')
    def _typed(self, n, v=None):
        """constant of the chosen numerical type, read from the text with all its digits"""
        if v is None: s = ast.get_source_segment(self.src, n) or repr(n.value); v = float(s) if type(n.value) is builtins.float else complex(0, float(s[:-1]))
        k = '_c%d' % len(self.values); self.values[k] = v; return ast.copy_location(ast.Name(k, ast.Load()), n)
    def visit_Name(self, n):
        k = n.id.lower()
        if k in self.values: return n
        if isinstance(n.ctx, ast.Store): self.assigned.add(k); self.names.add(k)
        elif k == 'i' and k not in self.names: return ast.copy_location(ast.Constant(1j), n) if KIT is None else self._typed(n, 1j)      # imaginary unit, unless i is a variable
        elif k not in self.names and k not in CON: raise ExpressionError('Unknown name "%s"' % n.id)
        return ast.copy_location(ast.Name(k, n.ctx), n)
    def visit_BinOp(self, n):
        if not isinstance(n.op, OKB): _bad(n)
        self.generic_visit(n)
        if KIT is not None and not self.ieee and isinstance(n.op, ast.Div): return ast.copy_location(ast.Call(ast.Name('_div', ast.Load()), [n.left, n.right], []), n)
        if self.ieee and isinstance(n.op, (ast.Pow, ast.Div)): return ast.copy_location(ast.Call(ast.Name('_pow' if isinstance(n.op, ast.Pow) else '_div', ast.Load()), [n.left, n.right], []), n)
        if isinstance(n.op, ast.Pow) and not (KIT is None and isinstance(n.right, ast.Constant) and isinstance(n.right.value, int) and abs(n.right.value) < 1000):
            return ast.copy_location(ast.Call(ast.Name('_pow', ast.Load()), [n.left, n.right], []), n)
        return n
    def visit_UnaryOp(self, n): self.generic_visit(n); return n
    def visit_BoolOp(self, n): self.generic_visit(n); return n
    def visit_Compare(self, n):
        if any(isinstance(o, (ast.Is, ast.IsNot, ast.In, ast.NotIn)) for o in n.ops): _bad(n)
        self.generic_visit(n); return n
    def visit_IfExp(self, n): self.generic_visit(n); return n
    def visit_Call(self, n):
        if not isinstance(n.func, ast.Name) or n.keywords or any(isinstance(a, ast.Starred) for a in n.args): _bad(n)
        k = n.func.id.lower()
        if k in SPECIAL and k not in self.arrays: return self._special(n, k)
        args = [self.visit(a) for a in n.args]
        if k in self.arrays: return self._sub(n, k, args)            # x(1) as well as x[1]
        if k in FUN: name = 'f_' + k
        elif MORE and n.func.id in MORE and 'nat' in MORE[n.func.id]:     # these names distinguish capitals: gsl_sf_bessel_J0, gsl_sf_bessel_j0
            self.lib[n.func.id] = 1; name = 'lib_' + n.func.id
        elif CATALOG and k in CATALOG and CATALOG[k]['kind'] == 'F':
            self.lib[k] = 1; name = 'lib_' + k
        else: raise ExpressionError('Unknown function "%s"' % n.func.id)
        return ast.copy_location(ast.Call(ast.Name(name, ast.Load()), args, []), n)
    def _special(self, n, k):
        """integral(f, x, a, b), sum(f, k, a, b), prod(f, k, a, b), diff(f, x, x0), solve(f, x, a, b)"""
        need = 3 if k == 'diff' else 4
        if len(n.args) != need or not isinstance(n.args[1], ast.Name): raise ExpressionError('Use %s(expression, variable, %s)' % (k, 'point' if k == 'diff' else 'a, b'))
        v = n.args[1].id.lower(); lim = [self.visit(a) for a in n.args[2:]]; new = v not in self.names; self.names.add(v)
        body = self.visit(n.args[0])
        if new: self.names.discard(v)
        lam = ast.Lambda(ast.arguments([], [ast.arg(v)], None, [], [], None, []), body)
        self.special = True
        return ast.copy_location(ast.Call(ast.Name('sp_' + k, ast.Load()), [lam] + lim, []), n)
    def _sub(self, n, k, idx, ctx=None):
        s = idx[0] if len(idx) == 1 else ast.Tuple(idx, ast.Load())
        return ast.copy_location(ast.Subscript(ast.Name(k, ast.Load()), s, ctx or ast.Load()), n)
    def visit_Subscript(self, n):
        if not isinstance(n.value, ast.Name) or n.value.id.lower() not in self.arrays: _bad(n, 'Subscript of something that is not an array')
        s = n.slice; idx = s.elts if isinstance(s, ast.Tuple) else [s]
        if any(isinstance(i, ast.Slice) for i in idx): _bad(n)
        return self._sub(n, n.value.id.lower(), [self.visit(i) for i in idx], n.ctx)
    def visit_Assign(self, n):
        if len(n.targets) != 1: _bad(n)
        t = n.targets[0]
        if isinstance(t, ast.Call): t = ast.copy_location(ast.Subscript(t.func, t.args[0] if len(t.args) == 1 else ast.Tuple(t.args, ast.Load()), ast.Store()), t)
        if not isinstance(t, (ast.Name, ast.Subscript)): _bad(n)
        n.value = self.visit(n.value); n.targets = [self.visit(t)]; return n
    def visit_AugAssign(self, n):
        if not isinstance(n.target, (ast.Name, ast.Subscript)) or not isinstance(n.op, OKB): _bad(n)
        if KIT is not None:
            t = ast.parse(ast.unparse(n.target), mode='eval').body; ast.copy_location(t, n); return self.visit_Assign(ast.copy_location(ast.Assign([n.target], ast.copy_location(ast.BinOp(t, n.op, n.value), n)), n))
        n.value = self.visit(n.value); n.target = self.visit(n.target); return n
    def visit_If(self, n): self.generic_visit(n); return n
    def visit_Pass(self, n): return n
    def visit_For(self, n):
        c = n.iter
        if n.orelse or not isinstance(n.target, ast.Name) or not (isinstance(c, ast.Call) and isinstance(c.func, ast.Name) and c.func.id == 'range' and 1 <= len(c.args) <= 3): _bad(n, 'Loops must have the form "for i in range(a, b):"')
        n.target = self.visit(n.target); c.args = [self.visit(a) for a in c.args]; c.func = ast.copy_location(ast.Name('range', ast.Load()), c); n.body = [self.visit(b) for b in n.body]; return n
    def visit_Expr(self, n): n.value = self.visit(n.value); return n
    def visit_Module(self, n): n.body = [self.visit(b) for b in n.body]; return n
    def visit_Expression(self, n): n.body = self.visit(n.body); return n
    def generic_visit(self, n):
        if not isinstance(n, (ast.BinOp, ast.UnaryOp, ast.BoolOp, ast.Compare, ast.IfExp, ast.If, ast.operator, ast.unaryop, ast.boolop, ast.cmpop, ast.expr_context)): _bad(n)
        return super().generic_visit(n)

class Arr:
    """one-based view of a storage list"""
    __slots__ = ('d', 'o', 'ld')
    def __init__(self, r, ld=None): self.d, self.o = r[0], r[1] - 1; self.ld = ld
    def _i(self, i):
        if type(i) is tuple:
            if len(i) != 2 or not self.ld: raise ExpressionError('wrong number of subscripts')
            return self.o + int(i[0]) + self.ld*(int(i[1]) - 1)
        return self.o + int(i)
    def __getitem__(self, i):
        k = self._i(i)
        if k <= self.o: raise ExpressionError('subscripts start at 1')
        return self.d[k]
    def __setitem__(self, i, v):
        k = self._i(i)
        if k <= self.o: raise ExpressionError('subscripts start at 1')
        self.d[k] = float(v) if type(v) is int else v

EPS = 2.220446049250313e-16             # machine precision; becomes the one of the chosen type in the other copies of this module
def _integral(f, a, b):
    from . import engine
    ea, er, bad = (1e-13, 1e-11, 1e-6) if KIT is None else (450*EPS, 1000*EPS, max(1e-6, 200*EPS))
    out = [([0.0], 0) for _ in range(2)]; g = lambda r: float(f(r[0][r[1]])); ne, ie, la = ([0], 0), ([0], 0), ([0], 0); W, IW = ([0.0]*2000, 0), ([0]*500, 0)
    engine._errors(); tail = [([ea], 0), ([er], 0), out[0], out[1], ne, ie, ([500], 0), ([2000], 0), la, IW, W]
    if math.isinf(a) or math.isinf(b):
        s = 1
        if a > b: a, b, s = b, a, -1
        kind, bound = (2, 0.0) if math.isinf(a) and math.isinf(b) else (1, a) if math.isinf(b) else (-1, b)
        engine.routine('dqagi')(g, ([float(bound)], 0), ([kind], 0), *tail); r = s*out[0][0][0]
    else: engine.routine('dqags')(g, ([float(a)], 0), ([float(b)], 0), *tail); r = out[0][0][0]
    if ie[0][0] in (1, 3, 4, 5, 6) and out[1][0][0] > bad*max(1, abs(r)): raise ArithmeticError('The integral did not converge')
    return r
def _solve(f, a, b):
    from . import engine
    tol = 1e-14 if KIT is None else 4*EPS
    B, C, F = ([float(a)], 0), ([float(b)], 0), ([0], 0); engine._errors()
    engine.routine('dfzero')(lambda r: float(f(r[0][r[1]])), B, C, ([(a + b)/2], 0), ([tol], 0), ([tol], 0), F)
    if F[0][0] not in (1, 2): raise ArithmeticError('No sign change was found between the limits')
    return B[0][0]
def _diff(f, x):
    h, n = (1e-3, 5) if KIT is None or 10 < KIT.T.digits10 < 17 else (0.1, 3) if KIT.T.digits10 < 17 else (0.1, 8) if KIT.T.digits10 < 40 else (0.05, 12)
    h = h*max(1.0, abs(x)); T = [[(f(x + h) - f(x - h))/(2*h)]]
    for i in range(1, n):
        h /= 2; T.append([(f(x + h) - f(x - h))/(2*h)])
        for j in range(1, i + 1): T[i].append(T[i][j-1] + (T[i][j-1] - T[i-1][j-1])/(4**j - 1))
    return T[-1][-1]
def _prod(f, a, b):
    r = 1
    for k in range(int(a), int(b) + 1): r *= f(k)
    return r
SPECIAL = {'integral': _integral, 'sum': lambda f, a, b: math.fsum(f(k) for k in range(int(a), int(b) + 1)), 'prod': _prod, 'diff': _diff, 'solve': _solve}

def lib_function(name):
    from . import engine
    if name not in engine.MORE: return engine.simple(name)
    f = engine.runner(name).simple(name); return f if KIT is None else engine.typed_simple(name, f)

def _env(chk):
    g = {'__builtins__': {}, '_pow': _pow, 'range': range, **chk.values}
    if KIT is not None: g['_div'] = KIT.div
    g.update({'f_' + k: v for k, v in FUN.items()}); g.update(CON)
    g.update({'sp_' + k: v for k, v in SPECIAL.items()})
    for k in chk.lib: g['lib_' + k] = lib_function(k)
    if chk.ieee: g.update({'f_' + k: _ieee(v) for k, v in FUN.items()}); g.update(_pow=_pow_ieee, _div=_div_ieee)
    return g

def _parse(src, mode):
    if not isinstance(src, str) or not src.strip(): raise ExpressionError('The expression is empty')
    if len(src) > MAXLEN: raise ExpressionError('The expression is too long')
    s = '\n'.join(normalise(l.split('#')[0].rstrip()) for l in src.strip('\n').split('\n'))
    if mode == 'eval': s = s.strip()
    try: t = ast.parse(s, mode=mode); t.text = s; return t
    except SyntaxError as e: raise ExpressionError('Syntax error near "%s"' % (e.text or s).strip()[:60])

def compile_expr(src, variables=(), ieee=False):
    """expression text -> Python callable of the given variables"""
    t = _parse(src, 'eval'); chk = _Check([v.lower() for v in variables], [], ieee, t.text); t = chk.visit(t)
    lam = ast.Expression(ast.Lambda(ast.arguments([], [ast.arg(v.lower()) for v in variables], None, [], [], None, []), t.body))
    return eval(compile(ast.fix_missing_locations(lam), '<expression>', 'eval'), _env(chk))

def compile_procedure(src, sig, ieee=False):
    """user text -> callable that follows the library calling convention"""
    if not sig: return lambda *a: 0.0
    a = sig['args']; names = [x['n'].lower() for x in a]; arrays = [x['n'].lower() for x in a if x['k'] == 'a']
    if sig['kind'] == 'F' and len(a) == 1 and a[0]['k'] == 's' and '\n' not in src.strip() and '=' not in re.sub(r'[<>=!]=', '', src):
        f = compile_expr(src, names, ieee)
        if sig['t'] == 'C': return lambda r: complex(f(r[0][r[1]]))
        return lambda r: float(f(r[0][r[1]]))
    t = _parse(src, 'exec'); chk = _Check(names, arrays, ieee, t.text); t = chk.visit(t); body = t.body
    if sig['kind'] == 'F':
        last = body[-1]
        if isinstance(last, ast.Expr): body[-1] = ast.Return(last.value)
        elif isinstance(last, ast.Assign) and isinstance(last.targets[0], ast.Name): body.append(ast.Return(ast.Name(last.targets[0].id, ast.Load())))
        else: raise ExpressionError('The last line must give the value of the function')
    lines = ['def user(%s):' % ', '.join('_%d' % i for i in range(len(a)))]
    for i, x in enumerate(a):
        n = names[i]
        if x['k'] == 's': lines.append('    %s = _%d[0][_%d[1]]' % (n, i, i))
    for i, x in enumerate(a):
        if x['k'] == 'a':
            ld = x.get('ld'); ld = ld.lower() if ld and (ld.isdigit() or ld.lower() in names) else 'None'
            lines.append('    %s = _Arr(_%d, %s)' % (names[i], i, ld))
    ret = []
    for i, x in enumerate(a):
        if x['k'] == 's' and names[i] in chk.assigned: ret.append('    _%d[0][_%d[1]] = %s' % (i, i, names[i] if x['t'] in 'CLS' else ('float(%s)' if x['t'] in 'RD' else 'int(%s)') % names[i]))
    code = '\n'.join(lines) + '\n' + '\n'.join('    ' + l for l in ast.unparse(ast.fix_missing_locations(t)).split('\n')) + '\n' + '\n'.join(ret)
    g = _env(chk); g['_Arr'] = Arr; g['float'] = float; g['int'] = int
    exec(compile(code, '<user function>', 'exec'), g)
    u = g['user']
    if sig['kind'] == 'F' and sig['t'] in ('R', 'D'): return lambda *r: float(u(*r))
    return u

# ------------------------------------------------------------------ presentation MathML
GREEK = dict(alpha='α', beta='β', theta='θ', lam='λ', mu='μ', nu='ν', omega='ω', phi='φ', rho='ρ', sigma='σ', tau='τ', eps='ε', pi='π', delta='δ', inf='∞', euler='γ')
def mathml(src):
    """equation preview of an expression or of a multi-line function body"""
    t = _parse(src, 'exec'); E = html.escape
    P = {ast.Add: 1, ast.Sub: 1, ast.Mult: 2, ast.Div: 4, ast.Mod: 2, ast.FloorDiv: 2, ast.Pow: 3}
    mo = lambda s: '<mo>%s</mo>' % s
    def par(x): return '<mrow>%s%s%s</mrow>' % (mo('('), x, mo(')'))
    def w(n, p=0):
        if isinstance(n, ast.Constant):
            s = repr(n.value)
            m = re.match(r'^(-?[\d.]+)e([+-]?\d+)$', s)
            return '<mrow><mn>%s</mn><mo>×</mo><msup><mn>10</mn><mn>%d</mn></msup></mrow>' % (m.group(1), int(m.group(2))) if m else '<mn>%s</mn>' % E(s)
        if isinstance(n, ast.Name):
            m = re.match(r'^([A-Za-z]+)(\d+)$', n.id); b = lambda s: '<mi>%s</mi>' % E(GREEK.get(s.lower(), s))
            return '<msub>%s<mn>%s</mn></msub>' % (b(m.group(1)), m.group(2)) if m else b(n.id)
        if isinstance(n, ast.UnaryOp):
            r = '<mrow>%s%s</mrow>' % (mo('¬' if isinstance(n.op, ast.Not) else '−' if isinstance(n.op, ast.USub) else '+'), w(n.operand, 2)); return par(r) if p > 1 else r
        if isinstance(n, ast.Subscript):
            i = n.slice.elts if isinstance(n.slice, ast.Tuple) else [n.slice]
            return '<msub>%s<mrow>%s</mrow></msub>' % (w(n.value), mo(',').join(w(k) for k in i))
        if isinstance(n, ast.BinOp):
            o = type(n.op); q = P.get(o, 1)
            if o is ast.Div: return '<mfrac><mrow>%s</mrow><mrow>%s</mrow></mfrac>' % (w(n.left), w(n.right))
            if o is ast.Pow: return '<msup><mrow>%s</mrow><mrow>%s</mrow></msup>' % (w(n.left, 4) if not isinstance(n.left, ast.BinOp) else par(w(n.left)), w(n.right))
            sym = {ast.Add: '+', ast.Sub: '−', ast.Mult: '·', ast.Mod: 'mod', ast.FloorDiv: '÷'}[o]
            if o is ast.Mult and isinstance(n.left, ast.Constant) and not isinstance(n.right, ast.Constant): sym = '&#8290;'
            r = '<mrow>%s%s%s</mrow>' % (w(n.left, q), mo(sym), w(n.right, q + (o is ast.Sub))); return par(r) if p > q else r
        if isinstance(n, ast.Compare): return '<mrow>' + w(n.left) + ''.join(mo({ast.Lt: '&lt;', ast.LtE: '≤', ast.Gt: '&gt;', ast.GtE: '≥', ast.Eq: '=', ast.NotEq: '≠'}.get(type(o), '?')) + w(c) for o, c in zip(n.ops, n.comparators)) + '</mrow>'
        if isinstance(n, ast.BoolOp): return '<mrow>' + mo('∧' if isinstance(n.op, ast.And) else '∨').join(w(v) for v in n.values) + '</mrow>'
        if isinstance(n, ast.IfExp):
            return '<mrow>%s<mtable columnalign="left"><mtr><mtd>%s</mtd><mtd><mrow><mtext>if </mtext>%s</mrow></mtd></mtr><mtr><mtd>%s</mtd><mtd><mtext>otherwise</mtext></mtd></mtr></mtable></mrow>' % (mo('{'), w(n.body), w(n.test), w(n.orelse))
        if isinstance(n, ast.Call):
            f = getattr(n.func, 'id', '?').lower(); a = [w(x) for x in n.args]
            if f == 'sqrt' and a: return '<msqrt>%s</msqrt>' % a[0]
            if f == 'cbrt' and a: return '<mroot><mrow>%s</mrow><mn>3</mn></mroot>' % a[0]
            if f == 'abs' and a: return '<mrow>%s%s%s</mrow>' % (mo('|'), a[0], mo('|'))
            if f == 'exp' and a: return '<msup><mi>e</mi><mrow>%s</mrow></msup>' % a[0]
            if f in ('integral', 'sum', 'prod') and len(a) == 4:
                if f == 'integral': return '<mrow><msubsup><mo>∫</mo><mrow>%s</mrow><mrow>%s</mrow></msubsup>%s<mspace width="0.2em"/><mi>d</mi>%s</mrow>' % (a[2], a[3], a[0], a[1])
                return '<mrow><munderover><mo>%s</mo><mrow>%s<mo>=</mo>%s</mrow><mrow>%s</mrow></munderover>%s</mrow>' % ('∑' if f == 'sum' else '∏', a[1], a[2], a[3], a[0])
            if f == 'gamma': f = 'Γ'
            return '<mrow><mi>%s</mi>%s</mrow>' % (E(f), par(mo(',').join(a)))
        _bad(n)
    rows = []
    def st(body, ind):
        for n in body:
            pad = '<mspace width="%dem"/>' % (2*ind) if ind else ''
            if isinstance(n, ast.Assign): rows.append(pad + w(n.targets[0]) + mo('=') + w(n.value))
            elif isinstance(n, ast.AugAssign): rows.append(pad + w(n.target) + mo('←') + w(ast.BinOp(n.target, n.op, n.value)))
            elif isinstance(n, ast.Expr): rows.append(pad + w(n.value))
            elif isinstance(n, ast.If):
                rows.append(pad + '<mtext>if&#160;</mtext>' + w(n.test)); st(n.body, ind+1)
                if n.orelse: rows.append(pad + '<mtext>otherwise</mtext>'); st(n.orelse, ind+1)
            elif isinstance(n, ast.For): rows.append(pad + '<mtext>for&#160;</mtext>' + w(n.target) + mo('∈') + w(n.iter)); st(n.body, ind+1)
            elif not isinstance(n, ast.Pass): _bad(n)
    st(t.body, 0)
    inner = '<mrow>%s</mrow>' % rows[0] if len(rows) == 1 else '<mtable columnalign="left">' + ''.join('<mtr><mtd><mrow>%s</mrow></mtd></mtr>' % r for r in rows) + '</mtable>'
    return '<math xmlns="http://www.w3.org/1998/Math/MathML" display="block">%s</math>' % inner
