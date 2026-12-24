"""Python version of the test support of the GNU Scientific Library (test/results.c)."""
import math
from ._rt import _form, _s
count = [0, 0]; failures = []; verbose = [0]
MIN = 2.2250738585072014e-308
def _upd(bad, d, a, more=''):
    count[0] += 1
    if bad: count[1] += 1; failures.append(_form(d, a) + more)
def gsl_test(status, d, *a): _upd(status, d, a)
def _special(r, e):
    if r != r or e != e: return int((r != r) != (e != e))
    if math.isinf(r) or math.isinf(e): return int(r != e)
    if 0 < abs(e) < MIN: return -1
    return None
def gsl_test_rel(r, e, tol, d, *a):
    s = _special(r, e)
    if s is None: s = int(abs(r - e)/abs(e) > tol) if e != 0 else int(abs(r) > tol)
    _upd(s, d, a, ' (%r observed vs %r expected) %.3g' % (r, e, tol))
def gsl_test_abs(r, e, tol, d, *a):
    s = _special(r, e)
    if s is None: s = int(abs(r - e) > tol)
    _upd(s, d, a, ' (%r observed vs %r expected) %.3g' % (r, e, tol))
def gsl_test_factor(r, e, f, d, *a):
    s = _special(r, e)
    if s is None:
        if r == e: s = 0
        elif e == 0: s = 1
        else: u = r/e; s = int(u > f or u < 1/f)
    _upd(s, d, a, ' (%r observed vs %r expected) factor %g' % (r, e, f))
def gsl_test_int(r, e, d, *a): _upd(r != e, d, a, ' (%r observed vs %r expected)' % (r, e))
def gsl_test_str(r, e, d, *a): _upd(_s(r) != _s(e), d, a, ' (%r observed vs %r expected)' % (_s(r), _s(e)))
def gsl_test_verbose(v): verbose[0] = v
def gsl_test_summary(): return int(count[1] > 0)
