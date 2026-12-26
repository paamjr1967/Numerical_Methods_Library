"""Recovers the digits that the translation to binary64 dropped from the constants of the original sources.

Every constant of the Python code with 11 or more digits is looked up among the numbers, and the products and quotients
of numbers, of the original Fortran, C and C++ files.  The results, src/nmlib/data/constants.json and gsl_constants.json, give the complete text.
Use: python make_constants.py SLATEC_folder GSL_folder BOOST_include_folder      Part of Numerical_Methods_Library.  MIT License."""
import ast, bisect, collections, json, math, re, sys
from fractions import Fraction
from pathlib import Path
import mpmath
mpmath.mp.dps = 110
ROOT = Path(__file__).resolve().parent.parent.parent/'src/nmlib'
def digits(x): return len(repr(x).split('e')[0].replace('.', '').strip('0'))
def used(d):
    """constants with many digits and the files that hold them"""
    r = collections.defaultdict(set)
    for p in (ROOT/d).rglob('*.py'):
        for n in ast.walk(ast.parse(p.read_text())):
            if isinstance(n, ast.Constant) and type(n.value) is float and digits(n.value) >= 11 and n.value < 1e400: r[n.value].add(str(p.relative_to(ROOT)))
    return r
M = mpmath.mp
MACRO = {'M_E': M.e, 'M_LOG2E': 1/M.log(2), 'M_LOG10E': 1/M.log(10), 'M_SQRT2': M.sqrt(2), 'M_SQRT1_2': 1/M.sqrt(2), 'M_SQRT3': M.sqrt(3), 'M_PI': +M.pi, 'M_PI_2': M.pi/2, 'M_PI_4': M.pi/4, 'M_SQRTPI': M.sqrt(M.pi), 'M_2_SQRTPI': 2/M.sqrt(M.pi), 'M_1_PI': 1/M.pi, 'M_2_PI': 2/M.pi, 'M_LN10': M.log(10), 'M_LN2': M.log(2), 'M_LNPI': M.log(M.pi), 'M_EULER': +M.euler, 'LOG_2': M.log(2)}
NUM = r'(?:\d+\.\d*|\.\d+|\d+)(?:[eEdDqQ][-+]?\d+)?'
def text(v):
    s = mpmath.nstr(v, 90, min_fixed=0, max_fixed=0, strip_zeros=True) if not isinstance(v, Fraction) else mpmath.nstr(M.mpf(v.numerator)/v.denominator, 90, min_fixed=0, max_fixed=0)
    return s
def harvest(src, macros, fortran=False):
    """double value -> best text"""
    best = {}
    def add(x, t, n):
        if x and n > best.get(x, ('', 0))[1]: best[x] = (t, n)
    if fortran:
        for m in re.finditer(r'(?<![\w.])((?:\d[\d ]*\.[\d ]*|\.[\d ]+|\d[\d ]*)(?:[EDed] ?[-+]? ?\d+)?)', src):
            t = m.group(1).replace(' ', '').upper().replace('D', 'E').strip()
            try: add(float(t), t.lower(), len(t.split('E')[0].replace('.', '').strip('0')))
            except ValueError: pass
        return best
    for m in re.finditer(r'(?<![\w.])(%s)(?=[fFlLuUqQ]*\b|[^\w.])' % NUM, src):
        t = m.group(1).lower()
        try: add(float(t), t, len(t.split('e')[0].replace('.', '').strip('0')))
        except ValueError: pass
    word = r'(?:%s[fFlLuU]*|%s)' % (NUM, '|'.join(sorted(macros, key=len, reverse=True)) if macros else NUM)
    for m in re.finditer(r'(?<![\w.])[-(\s]*%s(?:[\s()]*[-+*/][\s(]*[-+]?\s*%s[)\s]*)+' % (word, word), src):
        s = re.sub(r'(?<=[\d.])[fFlLuU]+\b', '', re.sub(r'\s+', '', m.group(0)))
        toks = [s] + [s[a:b] for a in range(len(s)) for b in range(a + 3, len(s) + 1) if (a == 0 or s[a-1] in '(+-') and (b == len(s) or s[b] in ')+-') and len(s) < 160]
        for q in dict.fromkeys(toks):
            q = q.strip()
            while q.count('(') > q.count(')') and q[:1] == '(': q = q[1:]
            while q.count(')') > q.count('(') and q[-1:] == ')': q = q[:-1]
            try: t = ast.parse(q, mode='eval').body
            except SyntaxError: continue
            for n in ast.walk(t):
                if isinstance(n, ast.BinOp):
                    try: e, f, k = value(n, q)
                    except (ValueError, ZeroDivisionError, OverflowError, TypeError, KeyError): continue
                    if k and isinstance(f, float) and f == f and digits(f) >= 11: add(abs(f), text(abs(e)), min(k, 90))
    return best
def value(n, q):
    """exact value, binary64 value and number of valid digits of a constant expression"""
    if isinstance(n, ast.Constant):
        if type(n.value) is int: return Fraction(n.value), n.value, 999
        t = ast.get_source_segment(q, n); c = len(t.lower().split('e')[0].replace('.', '').strip('0')); return Fraction(t), n.value, 999 if c < 15 else c
    if isinstance(n, ast.Name): return MACRO[n.id], float(MACRO[n.id]), 100
    if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)): e, f, k = value(n.operand, q); return (-e, -f, k) if isinstance(n.op, ast.USub) else (e, f, k)
    if isinstance(n, ast.BinOp):
        a, x, i = value(n.left, q); b, y, j = value(n.right, q)
        if isinstance(a, Fraction) != isinstance(b, Fraction): a, b = (M.mpf(v.numerator)/v.denominator if isinstance(v, Fraction) else v for v in (a, b))
        o = type(n.op)
        if o is ast.Add: return a + b, x + y, min(i, j)
        if o is ast.Sub: return a - b, x - y, min(i, j)
        if o is ast.Mult: return a*b, x*y, min(i, j)
        if o is ast.Div:
            if type(x) is int and type(y) is int: return Fraction(int(a/b)), int(a/b), 999
            return a/b, x/y, min(i, j)
    raise ValueError
def named():
    """constants of mathematics, for numbers that the sources give with few digits"""
    B = {'pi': M.pi, 'e': M.e, 'g': M.euler, 'l2': M.log(2), 'l3': M.log(3), 'l10': M.log(10), 'lpi': M.log(M.pi), 'l2pi': M.log(2*M.pi), 's2': M.sqrt(2), 's3': M.sqrt(3), 's5': M.sqrt(5), 's6': M.sqrt(6), 's10': M.sqrt(10), 's15': M.sqrt(15), 'spi': M.sqrt(M.pi), 's2pi': M.sqrt(2*M.pi), 'phi': +M.phi, 'z3': M.zeta(3), 'cat': +M.catalan, 'c2': M.cbrt(2), 'c3': M.cbrt(3), 'ai': M.airyai(0), 'aip': -M.airyai(0, 1), 'bi': M.airybi(0), 'bip': M.airybi(0, 1), 'pi2': M.pi**2, 'pi3': M.pi**3, 'pi4': M.pi**4, 'g13': M.gamma(M.mpf(1)/3), 'g23': M.gamma(M.mpf(2)/3), 'g14': M.gamma(.25), 'g34': M.gamma(.75), 'exp-.5': M.exp(-.5), 'll2': M.log(M.log(2)), 'cb1': 2 - M.phi, 'erfi': M.erfinv(.5), 'qpi': M.sqrt(M.sqrt(M.pi)), 'cpi': M.cbrt(M.pi), 'mad': 1/(M.sqrt(2)*M.erfinv(.5)), 't1': M.tan(M.pi*M.mpf('0.475'))}
    r = {}
    for v in B.values():
        for k in [Fraction(a, b) for a in (1, 2, 3, 4, 5, 7, 8, 9, 16) for b in (1, 2, 3, 4, 5, 6, 8, 9, 12, 16, 24, 32, 90, 180)]:
            for w in (v, 1/v): x = w*k.numerator/k.denominator; r.setdefault(float(x), x)
    for p in range(1, 400):
        for x in (M.sqrt(p), 1/M.sqrt(p), M.log(p) if p > 1 else M.mpf(1), M.log10(p) if p > 1 else M.mpf(1)): r.setdefault(float(x), x)
    for n in range(2, 171): x = M.loggamma(n + 1); r.setdefault(float(x), x)
    return r
def nodes():
    """abscissae and weights of the Gauss-Kronrod and Gauss-Legendre rules with 90 digits"""
    r = {}
    def legendre(n):
        X = []
        for i in range(1, n//2 + 1):
            x = M.cos(M.pi*(i - M.mpf(1)/4)/(n + M.mpf(1)/2))
            for _ in range(9): p, d = lp(n, x); x -= p/d
            X.append(x)
        return X + ([M.mpf(0)] if n % 2 else [])
    def lp(n, x):
        a, b = M.mpf(1), x
        for k in range(1, n): a, b = b, ((2*k + 1)*x*b - k*a)/(k + 1)
        return (b, n*(x*b - a)/(x*x - 1) if x*x != 1 else None) if n else (a, M.mpf(0))
    for n in range(2, 65):
        for x in legendre(n): w = 2/((1 - x*x)*lp(n, x)[1]**2); r[float(x)] = x; r[float(w)] = w
    for n in (7, 10, 15, 20, 25, 30):                                          # Stieltjes polynomial in the basis of Legendre polynomials
        G = legendre(n); q = 2*(3*n//2 + 5); GX = [(s*x, 2/((1 - x*x)*lp(q, x)[1]**2)) for x in legendre(q) for s in ((1, -1) if x else (1,))]; m = n + 1
        P = lambda k, x: lp(k, x)[0] if k else M.mpf(1); I = {}
        ks = [k for k in range(m % 2, m, 2)]; js = [k for k in range(0, m) if (k + n + m) % 2 == 0]; tab = [[P(n, x)*w*P(k, x) for k in range(m + 1)] for x, w in GX]; val = [[P(k, x) for k in range(m + 1)] for x, w in GX]
        A = M.matrix(len(ks), len(ks)); b = M.matrix(len(ks), 1)
        for i, j in enumerate(js[:len(ks)] if len(js) >= len(ks) else js):
            j = js[len(js) - len(ks) + i]
            for c, k in enumerate(ks): A[i, c] = M.fsum(t[k]*v[j] for t, v in zip(tab, val))
            b[i] = -M.fsum(t[m]*v[j] for t, v in zip(tab, val))
        c = M.lu_solve(A, b); E = lambda x: P(m, x) + M.fsum(c[i]*P(k, x) for i, k in enumerate(ks))
        g = sorted(x for x in G); edges = [M.mpf(0)]*(m % 2 == 0 and 0 not in g) + g + [M.mpf(1)]; K = [M.mpf(0)] if m % 2 else []
        for a, z in zip(edges, edges[1:]):
            if a == z: continue
            K.append(M.findroot(E, (a + (z - a)*M.mpf('1e-9'), z), solver='anderson', tol=M.mpf(10)**-200, maxsteps=200, verify=False))
        X = sorted(set(K + G)); D = lambda x: M.diff(E, x)
        full = [x for x in X] ; pts = [-x for x in X if x] + X; N = len(pts)
        A = M.matrix(len(X), len(X)); b = M.matrix(len(X), 1)                # weights: even Legendre moments
        for i in range(len(X)):
            for j, x in enumerate(X): A[i, j] = P(2*i, x)*(2 if x else 1)
            b[i] = 2 if i == 0 else 0
        W = M.lu_solve(A, b)
        for x, w in zip(X, W): r[float(x)] = x; r[float(w)] = w
    r[0.3818300505051889] = r[0.3818300505051189]             # QK15W: the published weight has one wrong digit; it enters only the error estimate
    for k in range(1, 12): x = M.cos(k*M.pi/24); r[float(x)] = x
    for x, v in list(r.items()):                                              # sources whose last digit is not rounded
        for d in (-1, 1):
            y = x
            for _ in range(3): y = math.nextafter(y, d*9e9); r.setdefault(y, v)
    return r
def main(slatec, gsl, boost):
    N, Q = named(), nodes(); out = {}; L = sorted((float(v), v) for v in {**N, **Q}.values()); X = [a for a, b in L]
    for d, src, mac, f77 in (('routines', slatec, {}, True), ('gsl', gsl, MACRO, False), ('boost', boost, {}, False)):
        U = used(d); B = {}
        for p in sorted(Path(src).rglob('*')):
            if p.is_file() and p.suffix in ('.f', '.c', '.h', '.hpp', '.ipp', '.cpp'):
                s = p.read_text(errors='replace')
                if f77: s = '\n'.join(l[6:72].ljust(66) if len(l) > 5 and l[5] not in ' 0' and l[:1] not in 'Cc*' else '\n' + l[6:72] for l in s.split('\n') if l[:1] not in ('C', 'c', '*')); s = re.sub(r'\n(?!\n)', '', s)
                for x, (t, n) in harvest(s, mac, f77).items():
                    if x in U and n > B.get(x, ('', 0))[1]: B[x] = (t, n)
        r = {}; count = collections.Counter(); miss = {}
        for x in U:
            t, n = B.get(x, ('', 0)); y = Q.get(x) or N.get(x) or N.get(x*2) and N[x*2]/2
            if y is None and n < 17 and digits(x) >= 12:                      # published with 12 to 16 digits
                i = bisect.bisect(X, x); y = min((v for a, v in L[max(i-1, 0):i+1]), key=lambda v: abs(v - x), default=None)
                if y is not None and abs(y - x) > abs(y)*M.mpf(10)**(1 - digits(x)): y = None
            if y is None and math.frexp(x)[0] == 0.5: y = M.mpf(x)          # powers of two
            if y is None and digits(x) >= 14 and n < 75:                      # small fractions, written as decimals or computed by the compiler
                f = Fraction(x).limit_denominator(100000); g = Fraction(x).limit_denominator(5000)
                if f.denominator > 1 and float(f) == x: y = M.mpf(f.numerator)/f.denominator
                elif n < 17 and g.denominator > 1 and abs(float(g) - x) <= 0.51*10.0**-(digits(x) - 1 - math.floor(math.log10(x))): y = M.mpf(g.numerator)/g.denominator
            if n < 75 and y is not None and digits(x) >= 11 and (n < 17 or abs(M.mpf(t) - y) <= abs(y)*M.mpf(10)**(2 - min(n, 32))): t, n = text(y), 90; count['mathematics'] += 1
            if n >= 17: r[repr(x)] = t; count['%d digits' % (n if n < 34 else 34 if n < 74 else 75)] += 1
            elif digits(x) >= 15: count['none'] += 1; miss[x] = sorted(U[x])[:2]
        out[d] = dict(sorted(r.items())); print(d, len(U), dict(count)); json.dump({repr(k): v for k, v in miss.items()}, open('/tmp/miss_%s.json' % d, 'w'), indent=0)
    (ROOT/'data/gsl_constants.json').write_text(json.dumps(out.pop('gsl'), separators=(',', ':'))); (ROOT/'data/constants.json').write_text(json.dumps(out, separators=(',', ':')))
if __name__ == '__main__': main(*sys.argv[1:])
