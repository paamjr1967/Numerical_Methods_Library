"""Writes tests/fpa_reference.json: results of the arithmetic of the numerical types calculated with GMP, MPFR and MPC.

fpa_gmpy2.py is a second, independent implementation of the types; it needs `pip install gmpy2`.  Numbers are stored as interchange
words.  With an argument, such as 20000, the program compares that many random pairs of each type and writes nothing.
Part of Numerical_Methods_Library.  MIT License."""
import json, operator, random, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
sys.path[:0] = [str(ROOT/'src'), str(Path(__file__).resolve().parent)]
import fpa_gmpy2 as G
from nmlib import fpa as A
R = random.Random(754); OPS = {'add': operator.add, 'sub': operator.sub, 'mul': operator.mul, 'div': operator.truediv}
FUN = 'cbrt exp expm1 log log1p log2 log10 sin cos tan asin acos atan sinh cosh tanh asinh acosh atanh erf erfc gamma lgamma'.split()
def word(T):
    c = R.random()
    if c < .3: return R.getrandbits(T.width)
    if c < .4: return T(R.choice(['0', '-0', 'inf', '-inf', 'nan', '1', '-1', '2', '0.5', '3', '10'])).bits()
    return T(repr((R.random() - .5)*10**R.uniform(-4, 4))).bits()
def same(x, y): return x.isnan() and y.isnan() or (x.bits() == y.bits() if x.radix == 2 else not x.isnan() and not y.isnan() and x == y.to_decimal() and x.signbit() == y._v.is_signed())
def main(n):
    out = {}; bad = total = 0
    for a, b in zip(A.formats, G.formats):
        rows = []; fun = []
        for _ in range(n or 150):
            x, y = word(b), word(b); r = [f(b.from_bits(x), b.from_bits(y)) for f in OPS.values()] + [G.sqrt(b.from_bits(x))]
            mine = [f(a.from_bits(x), a.from_bits(y)) for f in OPS.values()] + [A.sqrt(a.from_bits(x))]; total += 5; bad += sum(not same(p, q) for p, q in zip(mine, r))
            rows.append(['%x' % v for v in (x, y)] + ['nan' if v.isnan() else '%x' % v.bits() for v in r])
        for f in FUN:
            for _ in range(max((n or 0)//40, 6)):
                x = b(repr((R.random() - .5)*10**R.uniform(-3, 1.5))); r = getattr(G, f)(x); total += 1; bad += not same(getattr(A, f)(a.from_bits(x.bits())), r); fun.append([f, '%x' % x.bits(), 'nan' if r.isnan() else '%x' % r.bits()])
        out[a.__name__] = {'operations': rows, 'functions': fun}
    print(total, 'results compared,', bad, 'different')
    if not n: (ROOT/'tests/fpa_reference.json').write_text(json.dumps(out, separators=(',', ':')))
if __name__ == '__main__': main(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
