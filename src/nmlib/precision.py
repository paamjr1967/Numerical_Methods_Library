"""Runs the whole library in any IEEE 754 format.

The routines are written for the numbers of Python (binary64).  engine('binary128') loads a second copy of the same
files in which `float`, `complex`, `math`, `cmath` and every constant belong to the chosen format, so each operation of
each routine is rounded to that format.  The files themselves are not changed and binary64 keeps its speed and results.
Part of Numerical_Methods_Library.  MIT License."""
import ast, copy, importlib, importlib.abc, importlib.util, json, math, os, re, sys
from decimal import Decimal
from fractions import Fraction

FORMATS = ('binary16', 'binary32', 'binary64', 'binary128', 'binary256', 'decimal32', 'decimal64', 'decimal128')
DEFAULT = 'binary64'
HERE = os.path.dirname(os.path.abspath(__file__)); PREFIX = 'nmlib_'
_kits = {}; _constants = None
def _figures(s): return len(s.split('e')[0].replace('.', '').strip('0'))

class Kit:
    """what a copy of the library needs: real and complex classes, functions, constants and the record of accuracy"""
    def __init__(self, name):
        from . import fpa
        T = self.T = fpa.make(name, python=True); C = self.C = fpa.complex_type(T); self.name = name; self.fpa = fpa; self.fast = False; self.limit = [999]
        self.bits = T.p if T.radix == 2 else -(-T.p*33219281//10**7); self.math = _math(T, fpa); self.cmath = _cmath(T, C, fpa); self.cache = {}
        self.machine = _machine(T, fpa)
    def limited(self, d):
        """called by the functions whose fixed coefficients have d digits"""
        if d < self.limit[0]: self.limit[0] = d
    def rounded(self, x):
        """binary64 number rounded once to this type"""
        return self.T(Fraction(x)) if x and math.isfinite(x) else self.T(repr(x))
    def div(self, a, b):
        """quotient of two values that may both be integers"""
        return self.T(a)/b if type(a) is int and type(b) is int else a/b
    def pow(self, a, b): return self.T(a)**b if type(a) is int and type(b) is int and b < 0 else a**b
    def constant(self, x, lib):
        """value of a constant of the source and number of digits with which it is known"""
        k = (x, lib)
        if k in self.cache: return self.cache[k]
        global _constants
        if _constants is None:
            with open(os.path.join(HERE, 'data', 'constants.json'), encoding='utf-8') as f: _constants = json.load(f)
            g = os.path.join(HERE, 'data', 'gsl_constants.json')
            if os.path.exists(g):
                with open(g, encoding='utf-8') as f: _constants['gsl'] = json.load(f)
        T = self.T; s = repr(x); v = _special(x, self) if lib != 'checks' else None
        if v is not None: r = v, 999
        else:
            t = _constants.get(lib, {}).get(s) or (_constants['routines'].get(s) or _constants['boost'].get(s) if lib == 'nmlib' else None)
            d = _figures(t) if t else 999 if _figures(s) < 15 else 16; y = T(t or s)
            if x and not y: y = T.smallest                                    # guards such as 1e-300 stay different from zero, and finite
            elif y.isinf() and x != math.inf: y = T.largest
            r = y, 999 if d > 70 else d
        self.cache[k] = r; return r

class _Namespace: pass
def _wrap(f, T):
    """function with the errors of the module math: domain (ValueError) and range (OverflowError)"""
    poles = f.__name__ in ('log', 'log2', 'log10', 'log1p', 'atanh'); gamma = f.__name__ in ('gamma', 'lgamma')
    def g(x):
        if type(x) is not T: x = T(x)
        r = f(x)
        if r.isfinite(): return r
        if r.isnan():
            if x.isnan(): return r
            raise ValueError('math domain error')
        if x.isfinite():
            if poles or gamma and (not x or x.signbit()): raise ValueError('math domain error')
            raise OverflowError('math range error')
        return r
    g.__name__ = f.__name__; return g
def _math(T, F):
    m = _Namespace(); c = lambda x: x if type(x) is T else T(x)
    for n in 'sqrt cbrt exp exp2 expm1 log1p log2 log10 sin cos tan asin acos atan sinh cosh tanh asinh acosh atanh erf erfc gamma lgamma'.split(): setattr(m, n, _wrap(getattr(F, n), T))
    ln = _wrap(F.log, T); m.log = lambda x, b=None: ln(x) if b is None else ln(x)/ln(b); m.log.__name__ = 'log'
    def two(f):
        def g(x, y):
            x, y = c(x), c(y); r = f(x, y)
            if r.isfinite() or x.isnan() or y.isnan(): return r
            if r.isnan(): raise ValueError('math domain error')
            return r
        return g
    m.fmod, m.remainder = two(F.fmod), two(F.remainder); m.atan2 = lambda y, x: F.atan2(c(y), c(x))
    def power(x, y):
        x, y = c(x), c(y)
        if not x and y < 0: raise ValueError('math domain error')
        r = x**y
        if type(r) is not T: raise ValueError('math domain error')
        return r
    def ldexp(x, n):
        x = c(x); r = F.ldexp(x, n)
        if r.isinf() and x.isfinite(): raise OverflowError('math range error')
        return r
    def fsum(v): v = [c(x) for x in v]; return F.fsum(v) if v else T(0)
    m.pow = power; m.ldexp = ldexp; m.fsum = fsum; m.copysign = lambda x, y: F.copysign(c(x), c(y)); m.fabs = lambda x: abs(c(x)); m.hypot = lambda *x: F.hypot(*map(c, x)) if x else T(0)
    m.dist = lambda a, b: F.hypot(*(c(x) - y for x, y in zip(a, b))); m.degrees = lambda x: F.degrees(c(x)); m.radians = lambda x: F.radians(c(x))
    m.frexp = lambda x: F.frexp(c(x)); m.modf = lambda x: F.modf(c(x)); m.nextafter = lambda x, y: F.nextafter(c(x), c(y)); m.ulp = lambda x: F.ulp(c(x)); m.fma = lambda x, y, z: F.fma(c(x), c(y), c(z))
    for n, d in (('isfinite', True), ('isinf', False), ('isnan', False)): setattr(m, n, (lambda f, d: lambda x: f(x) if isinstance(x, (F.Number, float)) else d)(getattr(F, n), d))
    m.isclose = lambda a, b, rel_tol=T('1e-9'), abs_tol=T(0): F.isclose(c(a), c(b), rel_tol=c(rel_tol), abs_tol=c(abs_tol))
    for n in 'floor ceil trunc factorial comb perm gcd lcm prod isqrt'.split(): setattr(m, n, getattr(math, n))
    for n in ('pi', 'e', 'tau', 'inf', 'nan'): setattr(m, n, F.constant(T, n))
    return m
def _cmath(T, C, F):
    m = _Namespace(); c = lambda z: z if type(z) is C else C(z)
    for n in F._ComplexMath.NAMES: setattr(m, n, (lambda f: lambda z, *b: f(c(z), *map(c, b)))(getattr(F.cmath, n)))
    m.phase = lambda z: F.atan2(c(z).imag, c(z).real); m.polar = lambda z: (abs(c(z)), m.phase(z)); m.rect = lambda r, a: F.cmath.rect(T(r), T(a))
    for n in ('isfinite', 'isinf', 'isnan'): setattr(m, n, (lambda f: lambda z: f(c(z)))(getattr(F.cmath, n)))
    for n in ('pi', 'e', 'tau', 'inf', 'nan'): setattr(m, n, F.constant(T, n))
    return m

# ---------------------------------------------------------------- constants that describe the arithmetic
EPS, MIN, MAX = 2.0**-52, 2.0**-1022, (2 - 2.0**-52)*2.0**1023
def _machine(T, F):
    """the binary64 constants that belong to the arithmetic and their values in the format T"""
    e, lo, hi = T.epsilon, T.smallest, T.largest; r = {5e-324: T.tiny, 2.0**52: 1/e, 2.0**53: 2/e, 2.0**26: 1/F.sqrt(e), 134217729.0: T(T.radix)**-(-T.p//2) + 1}; up, down = math.inf, -math.inf; near = lambda v: (v, math.nextafter(v, up), math.nextafter(v, down), math.nextafter(math.nextafter(v, up), up), math.nextafter(math.nextafter(v, down), down))
    for x, y in ((EPS, e), (MIN, lo), (MAX, hi)):
        for k in range(2, 7):
            w = F.sqrt(y) if k == 2 else y**(T(1)/k)
            for z in near(x**(1/k)): r[z] = w
        for z in near(abs(math.log(x))): r[z] = abs(F.log(y))
    for z in near(2.0**-13): r.pop(z, None)
    r.update({1.1920928955078125e-07: e, 5.960464477539063e-08: e/2, 1.1754943508222875e-38: lo, 3.4028234663852886e+38: hi, MIN/EPS: lo/e, MIN/(50*EPS): lo/(50*e), EPS/168: e/168, 2.0**54: 4/e}); return r
def _special(x, kit):
    """constant built from the machine precision or from the limits of the range, or None"""
    T, M = kit.T, kit.machine
    if x in M: return M[x]
    if _figures(repr(x)) < 13: return None
    def factor(k):
        """simple multiple of a machine constant"""
        if not 1e-3 < k < 2e4: return None
        if k*64 == round(k*64): return T(Decimal(k))
        s = '%.3g' % k; return T(s) if abs(k - float(s)) <= 4e-16*k else None
    for u, w in ((EPS, T.epsilon), (MIN, T.smallest), (MAX, T.largest), (2.0**-26, M[2.0**-26])):
        if u == 2.0**-26 and not 1e-9 < x < 1e-6: continue
        k = factor(x/u)
        if k is not None: return w*k
    if 0 < abs(1 - x) < 1e-11:
        k = factor(abs(1 - x)/EPS)
        if k is not None: return 1 - T.epsilon*k if x < 1 else 1 + T.epsilon*k
    return None

# ---------------------------------------------------------------- second copy of the library
DESIGNED = ('gsl/specfunc', 'gsl/cdf', 'gsl/randist', 'boost/special_functions', 'boost/distributions')     # approximations that were chosen for 16 digits
EXACT = re.compile(r'boost/special_functions/(factorials|fibonacci|prime|trunc|round|sign|fpclassify|legendre|laguerre|hermite|chebyshev|gegenbauer|jacobi|next|ulp|relative_difference|hypot|ellint_r[cdfgj]|pow|math_fwd|modf|rsqrt|agm|logaddexp|logsumexp|logit|logistic_sigmoid|jacobi_theta|cardinal_b_spline)\.py'
                   r'|boost/distributions/(?!holtsmark|landau|mapairy|saspoint5|skew_normal|students_t|von_mises|non_central_[ft]|fisher_f|beta).*\.py'
                   r'|gsl/specfunc/(result|elementary|pow_int|laguerre|legendre_poly|gegenbauer|hermite|coupling)\.py|gsl/randist/|gsl/cdf/(?!tdist|hypergeometric|exppow)')
PARAMETERS = re.compile(r'(boost/(tools/(minima|roots|toms748_solve|cohen_acceleration|polynomial_roots)|optimization/)|gsl/(min|multimin|roots|multiroots|siman|deriv|sys)/|routines/([cs]|ch|[dz])?(chifa|chpfa|ssifa|sspfa|csifa|cspfa|dsifa|dspfa)\.py)')      # constants that guide a search and do not enter the result
class _Transform(ast.NodeTransformer):
    """replaces constants, imports of math and the operations in which two integers would give a binary64 number"""
    def __init__(self, kit, lib, path): self.kit = kit; self.lib = lib; self.path = path; self.bind = {}; self.known = {}; self.weak = {}; self.floor = False; self.tag = '_K_%s_' % re.sub(r'\W', '_', path[:-3])
    def _name(self, v, d): k = self.tag + str(len(self.bind)); self.bind[k] = v; self.known[k] = 999 if PARAMETERS.match(self.path) else d; return ast.Name(k, ast.Load())
    def visit_Constant(self, n):
        t = type(n.value); T = self.kit.T
        if t is float: return ast.copy_location(self._name(*self.kit.constant(n.value, self.lib)), n)
        if t is complex: return ast.copy_location(self._name(self.kit.C(T(repr(n.value.real)), T(repr(n.value.imag))), 999), n)
        if t is int and n.value == 53 and self.digits: return ast.copy_location(ast.Constant(self.kit.bits), n)       # digits of the format, in Boost
        return n
    def visit_List(self, n): d = self.digits; self.digits = d and len(n.elts) < 3; self.generic_visit(n); self.digits = d; return n
    def visit_JoinedStr(self, n): return n
    def visit_Call(self, n):
        d = self.digits
        if isinstance(n.func, ast.Name):
            if n.func.id in ('range', '_to_string'): self.digits = False
            if n.func.id == 'max' and self.lib == 'routines' and any(isinstance(a, ast.Constant) and a.value == 1e-18 for a in n.args): self.floor = True
        self.generic_visit(n); self.digits = d; return n
    def visit_BinOp(self, n):
        real = lambda a: isinstance(a, ast.Constant) and type(a.value) in (float, complex); keep = real(n.left) or real(n.right); whole = isinstance(n.right, ast.Constant) and type(n.right.value) is int and n.right.value >= 0
        self.generic_visit(n); f = '_kdiv' if isinstance(n.op, ast.Div) else '_kpow' if isinstance(n.op, ast.Pow) and not whole else None
        return n if keep or f is None else ast.copy_location(ast.Call(ast.Name(f, ast.Load()), [n.left, n.right], []), n)
    def visit_AugAssign(self, n):
        if not isinstance(n.op, ast.Div): self.generic_visit(n); return n
        t = copy.deepcopy(n.target); t.ctx = ast.Load(); return self.visit(ast.copy_location(ast.Assign([n.target], ast.copy_location(ast.BinOp(t, ast.Div(), n.value), n)), n))
    def visit_Import(self, n):
        return [ast.copy_location(ast.Assign([ast.Name(a.asname or a.name, ast.Store())], ast.Name('_k' + a.name, ast.Load())) if a.name in ('math', 'cmath') else ast.Import([a]), n) for a in n.names]
    def visit_ImportFrom(self, n):
        if n.level or n.module not in ('math', 'cmath'): return n
        return [ast.copy_location(ast.Assign([ast.Name(a.asname or a.name, ast.Store())], ast.Attribute(ast.Name('_k' + n.module, ast.Load()), a.name, ast.Load())), n) for a in n.names]
    def visit_FunctionDef(self, n):
        f = self.floor; self.floor = False; self.generic_visit(n); d = min(self.design, 18 if self.floor else 999); self.floor = f
        for q in ast.walk(n):
            if isinstance(q, ast.Name): d = min(d, self.known.get(q.id, 999), self.weak.get(q.id, 999))
        if d < self.kit.T.digits10 and self.lib != 'nmlib':
            i = 1 if isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant) else 0
            n.body.insert(i, ast.copy_location(ast.Expr(ast.Call(ast.Name('_klim', ast.Load()), [ast.Constant(d)], [])), n))
        return n
    def visit_Module(self, n):
        self.digits = self.lib == 'boost' and not self.path.endswith('prime.py'); self.design = 16 if self.path.startswith(DESIGNED) and not EXACT.match(self.path) else 999; body = []
        for s in n.body:                                                     # tables first: a function is limited by the tables that it reads
            if isinstance(s, (ast.FunctionDef, ast.ClassDef)): body.append(s); continue
            s = self.visit(s); s = s if isinstance(s, list) else [s]; body += s
            for t in s:
                if not isinstance(t, ast.Assign): continue
                d = min([self.known.get(q.id, 999) for q in ast.walk(t.value) if isinstance(q, ast.Name)] or [999])
                for g in t.targets:
                    for q in ast.walk(g):
                        if isinstance(q, ast.Name): self.weak[q.id] = min(d, self.weak.get(q.id, 999))
        n.body = [self.visit(s) if isinstance(s, (ast.FunctionDef, ast.ClassDef)) else s for s in body]; return n

SHARED = ('fpa', 'precision', 'highprec')
class _Loader(importlib.abc.Loader):
    def __init__(self, kit, path, lib, rel): self.kit = kit; self.path = path; self.lib = lib; self.rel = rel
    def create_module(self, spec): return None
    def exec_module(self, m):
        with open(self.path, encoding='utf-8') as f: s = f.read()
        k = self.kit
        if k.T.radix == 10 and self.rel in ('routines/bisect.py', 'routines/tridib.py', 'routines/tsturm.py'): s = s.replace('S1 = 2.0*(', 'S1 = 10.0*(').replace('abs(X0 - XU)/2.0', 'abs(X0 - XU)/20.0')      # the test that ends the bisection relies on radix 2
        t = _Transform(k, self.lib, self.rel); q = ast.fix_missing_locations(t.visit(ast.parse(s)))
        m.__dict__.update(t.bind); m.__dict__.update(float=k.T, complex=k.C, _kmath=k.math, _kcmath=k.cmath, _kdiv=k.div, _kpow=k.pow, _klim=k.limited, __kit__=k)
        old = k.limit[0]; exec(compile(q, self.path, 'exec'), m.__dict__); k.limit[0] = old               # tables calculated while a module loads do not count
        if self.rel in OVERRIDE: OVERRIDE[self.rel](m, k)
        _complete(m, k, self.lib, self.rel)
        if self.lib == 'routines' and self.rel[9:-3] in CAPPED: _cap(m, k, CAPPED[self.rel[9:-3]])
class _Alias(importlib.abc.Loader):
    def __init__(self, name): self.name = name
    def create_module(self, spec): m = importlib.import_module(self.name); self.spec = m.__spec__; return m
    def exec_module(self, m): m.__spec__ = self.spec
class _Finder(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        top, _, rest = name.partition('.'); f = top[len(PREFIX):]
        if not top.startswith(PREFIX) or f not in FORMATS or f == DEFAULT: return None
        if rest in SHARED: return importlib.util.spec_from_loader(name, _Alias('nmlib.' + rest))
        p = os.path.join(HERE, *rest.split('.')) if rest else HERE; folder = os.path.exists(os.path.join(p, '__init__.py')); q = os.path.join(p, '__init__.py') if folder else p + '.py'
        if not os.path.exists(q): return None
        lib = rest.split('.')[0]; lib = lib if lib in ('routines', 'gsl', 'boost', 'checks') else 'nmlib'
        return importlib.util.spec_from_file_location(name, q, loader=_Loader(kit(f), q, lib, os.path.relpath(q, HERE).replace(os.sep, '/')), submodule_search_locations=[p] if folder else None)

# functions that describe the arithmetic itself
def _d1mach(m, k): T = k.T; m.V = (T.smallest, T.largest, T.epsilon/T.radix, T.epsilon, k.fpa.log10(T(T.radix)))
def _i1mach(m, k): T = k.T; m.V = (5, 6, 7, 6, 32, 4, 2, 31, 2147483647, T.radix, T.p, T.emin + 1, T.emax + 1, T.p, T.emin + 1, T.emax + 1)
def _next(m, k):
    F, T = k.fpa, k.T
    def advance(x, n, *a):
        d = T('inf') if n > 0 else T('-inf')
        for _ in range(min(abs(int(n)), 10**6)): x = F.nextafter(x, d)
        return x
    m.float_next = lambda x, *a: F.nextafter(x, T('inf')); m.float_prior = lambda x, *a: F.nextafter(x, T('-inf')); m.nextafter = lambda x, y, *a: F.nextafter(x, y)
    m.float_advance = advance; m.float_distance = lambda a, b, *c: T(ordinal(b) - ordinal(a))
def ordinal(x):
    """position of a number in the ordered list of the numbers of its format"""
    if not x: return 0
    a = abs(x); T = type(x)
    if T.radix == 2: n = a.bits()
    else: k = max(a.v.adjusted(), T.emin); n = int(a.v.scaleb(T.p - 1 - k)) + (k - T.emin)*9*10**(T.p - 1)
    return -n if x.signbit() else n
def _completed(k, f, name, count=None):
    """f with the digits of the type, when f has fewer and the function is one of highprec"""
    from . import highprec
    def g(*a):
        old = k.limit[0]; k.limit[0] = 999; v = f(*a)
        if k.limit[0] < k.T.digits10 and not k.fast:
            w = highprec.improve(k, name, a[:count], v)
            if w is not None: v = w; k.limit[0] = 999
        k.limit[0] = min(old, k.limit[0]); return v
    return g
_PRIMITIVE = {'log1p': {'log1p log1p_2': 'boost_log1p', 'log1pmx log1pmx_2': 'boost_log1pmx'}, 'expm1': {'expm1 expm1_2': 'boost_expm1'}, 'erf': {'erf erf_2': 'boost_erf', 'erfc erfc_2': 'boost_erfc'}, 'digamma': {'digamma digamma_2': 'boost_digamma'}, 'detail/erf_inv': {'erf_inv erf_inv_2': 'boost_erf_inv', 'erfc_inv erfc_inv_2': 'boost_erfc_inv'},
              'gamma': {'tgamma tgamma_5 tgamma_6': 'boost_tgamma', 'lgamma_4 lgamma_5 lgamma_6': 'boost_lgamma', 'gamma_p gamma_p_2': 'boost_gamma_p', 'gamma_q gamma_q_2': 'boost_gamma_q', 'lgamma_p lgamma_p_2': 'boost_lgamma_p', 'lgamma_q lgamma_q_2': 'boost_lgamma_q', 'tgamma1pm1 tgamma1pm1_2': 'boost_tgamma1pm1', 'tgamma_delta_ratio tgamma_delta_ratio_2': 'boost_tgamma_delta_ratio', 'tgamma_ratio tgamma_ratio_2': 'boost_tgamma_ratio', 'gamma_p_derivative gamma_p_derivative_2': 'boost_gamma_p_derivative'},
              'beta': {'beta beta_4 beta_5': 'boost_beta', 'lbeta': 'gsl_sf_lnbeta', 'ibeta ibeta_2': 'boost_ibeta', 'ibetac ibetac_2': 'boost_ibetac', 'ibeta_derivative ibeta_derivative_2': 'boost_ibeta_derivative', 'libeta': 'log_ibeta', 'libetac': 'log_ibetac'}, 'cbrt': {'cbrt cbrt_2': 'boost_cbrt'}, 'powm1': {'powm1 powm1_2': 'boost_powm1'}, 'zeta': {'zeta zeta_2': 'boost_zeta'}, 'trigamma': {'trigamma trigamma_2': 'boost_trigamma'}, 'sqrt1pm1': {'sqrt1pm1 sqrt1pm1_2': 'boost_sqrt1pm1'}}
def _complete(m, k, lib, rel):
    """in the types with more than 17 digits the special functions of a module give all of them, also to the routines that call them"""
    if k.T.digits10 < 18: return
    from . import highprec
    d = m.__dict__; names = highprec.names()
    if lib == 'boost' and rel.startswith('boost/special_functions/'):
        for t, n in _PRIMITIVE.get(rel[24:-3], {}).items():
            for q in t.split():
                if callable(d.get(q)): d[q] = _completed(k, d[q], n)
    elif lib == 'gsl':
        for q in [q for q, f in d.items() if q[:6] == 'gsl_sf' and getattr(f, '__module__', '') == m.__name__]:
            if q in names: d[q] = _completed(k, d[q], q)
            elif q[-2:] == '_e' and q[:-2] in names: d[q] = _with_error(k, d[q], q[:-2])
    elif lib == 'routines':
        n = rel[9:-3]
        if n in names and n in d: d[n] = _by_reference(k, d[n], n)
def _with_error(k, f, name):
    """functions of GSL that store the value and its error"""
    from . import highprec
    def g(*a):
        old = k.limit[0]; k.limit[0] = 999; s = f(*a); r = a[-1]
        if k.limit[0] < k.T.digits10 and not k.fast and not s and hasattr(r, 'val') and type(r.val) is k.T:
            w = highprec.improve(k, name, a[:-1], r.val)
            if w is not None: r.val = w; r.err = abs(w)*k.T.epsilon; k.limit[0] = 999
        k.limit[0] = min(old, k.limit[0]); return s
    return g
def _by_reference(k, f, name):
    from . import highprec
    def g(*a):
        old = k.limit[0]; k.limit[0] = 999; x = [r[0][r[1]] for r in a]; v = f(*a)
        if k.limit[0] < k.T.digits10 and not k.fast:
            w = highprec.improve(k, name, x, v)
            if w is not None: v = w; k.limit[0] = 999
        k.limit[0] = min(old, k.limit[0]); return v
    return g
def _brt(m, k): m._f32 = lambda x: k.T(x)                 # single precision steps of C++ keep the chosen type
def _ulp(m, k): m.ulp = lambda x, *a: k.fpa.ulp(x)
CAPPED = {'c9lgmc': 11, 'r9knus': 16, 'd9knus': 31, 'cpsi': 17}      # short tables whose length depends on the precision: digits of the longest format that they serve
def _cap(m, k, d):
    """the routine sees the machine precision of a format with d digits"""
    T = k.T
    if T.digits10 <= d: return
    for n in ('r1mach', 'd1mach'):
        if hasattr(m, n):
            f = getattr(m, n); e = T(10)**-d
            setattr(m, n, lambda i, f=f: (k.limited(d), max(f(i), e/10 if i[0][i[1]] == 3 else e))[1] if i[0][i[1]] in (3, 4) else f(i))
OVERRIDE = {'routines/d1mach.py': _d1mach, 'routines/r1mach.py': _d1mach, 'routines/i1mach.py': _i1mach, 'boost/_rt.py': _brt, 'boost/special_functions/next.py': _next, 'boost/special_functions/ulp.py': _ulp}

# ---------------------------------------------------------------- interface
def check(name):
    if name not in FORMATS: raise ValueError('The numerical type must be one of ' + ', '.join(FORMATS))
    return name
def kit(name):
    if check(name) not in _kits: _kits[name] = Kit(name)
    return _kits[name]
_installed = []
def package(name):
    """name of the package that holds the copy of the library for a format"""
    if check(name) == DEFAULT: return 'nmlib'
    if not _installed: sys.meta_path.insert(0, _Finder()); _installed.append(True)
    return PREFIX + name
def load(name, module): return importlib.import_module(package(name) + '.' + module)
def engine(name=DEFAULT):
    """the library in one format: engine('decimal128').call('DGESL', {...})"""
    return load(name, 'engine')
def real(name=DEFAULT):
    """class of the real numbers of a format"""
    return float if check(name) == DEFAULT else kit(name).T
def text(v):
    """number -> text that gives the same number back"""
    return repr(v) if isinstance(v, (int, float)) else str(v)
def properties(name):
    """parameters of a format, as IEEE 754 defines them"""
    from . import fpa
    T = fpa.make(check(name), python=True); f = lambda x: format(x, '.5e')
    return {'name': name, 'radix': T.radix, 'width': T.width, 'precision': T.p, 'digits': T.digits10, 'max_digits': T.max_digits10, 'emin': T.emin, 'emax': T.emax, 'epsilon': f(T.epsilon), 'largest': f(T.largest), 'smallest': f(T.smallest), 'tiny': f(T.tiny)}
