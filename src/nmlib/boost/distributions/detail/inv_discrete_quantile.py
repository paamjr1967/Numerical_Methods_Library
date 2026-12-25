"""inv_discrete_quantile

Copyright John Maddock 2007.

Translated from boost/math/distributions/detail/inv_discrete_quantile.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _sign

class distribution_quantile_finder():
    def __init__(self, d, p, c):
        self.dist = _cp(d)
        self.target = p
        self.comp = c
    def __call__(self, x):
        return self.target - cdf_negative_binomial_complement(complement(self.dist, x)) if self.comp else cdf_negative_binomial(self.dist, x) - self.target
class distribution_quantile_finder_2():
    def __init__(self, d, p, c):
        self.dist = _cp(d)
        self.target = p
        self.comp = c
    def __call__(self, x):
        return self.target - cdf_poisson_complement(complement(self.dist, x)) if self.comp else cdf_poisson(self.dist, x) - self.target
class distribution_quantile_finder_3():
    def __init__(self, d, p, c):
        self.dist = _cp(d)
        self.target = p
        self.comp = c
    def __call__(self, x):
        return self.target - cdf_binomial_complement(complement(self.dist, x)) if self.comp else cdf_binomial(self.dist, x) - self.target
def adjust_bounds(a, _a, _a2):
    a[0][a[1]] += 2.220446049250313e-16 * a[0][a[1]]
def do_inverse_discrete_quantile_negative_binomial(dist, p, comp, guess, multiplier, adder, tol, max_iter):
    from ...distributions.negative_binomial import support_negative_binomial
    function = 'boost::math::do_inverse_discrete_quantile<%1%>'
    f = distribution_quantile_finder(_cp(dist), p, comp)
    min_bound = 0.0
    max_bound = 0.0
    min_bound, max_bound = support_negative_binomial(dist)
    if guess > max_bound:
        guess = max_bound
    if guess < min_bound:
        guess = min_bound
    fa = f(guess)
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    fb = fa
    a = [guess]
    b = [0.0]
    if fa == 0.0:
        return guess
    if guess < 10.0:
        b[0] = a[0]
        while a[0] < 10.0 and fa * fb >= 0.0:
            if fb <= 0.0:
                a[0] = b[0]
                b[0] = a[0] + 1.0
                if b[0] > max_bound:
                    b[0] = max_bound
                fb = f(b[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
                if fb == 0.0:
                    return b[0]
                if a[0] == b[0]:
                    return b[0]
            else:
                b[0] = a[0]
                a[0] = max(b[0] - 1.0, 0.0)
                if a[0] < min_bound:
                    a[0] = min_bound
                fa = f(a[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
                if fa == 0.0:
                    return a[0]
                if a[0] == b[0]:
                    return a[0]
    elif adder != 0.0 and a[0] + adder != a[0]:
        if fa < 0.0:
            b[0] = a[0] + adder
            if b[0] > max_bound:
                b[0] = max_bound
        else:
            b[0] = max(a[0] - adder, 0.0)
            if b[0] < min_bound:
                b[0] = min_bound
        fb = f(b[0])
        count[0] = (count[0] - 1) & 0xffffffffffffffff
        if fb == 0.0:
            return b[0]
        if count[0] != 0 and fa * fb >= 0.0:
            a[0] = b[0]
            fa = fb
            if fa < 0.0:
                b[0] = a[0] + adder
                if b[0] > max_bound:
                    b[0] = max_bound
            else:
                b[0] = max(a[0] - adder, 0.0)
                if b[0] < min_bound:
                    b[0] = min_bound
            fb = f(b[0])
            count[0] = (count[0] - 1) & 0xffffffffffffffff
        if a[0] > b[0]:
            a[0], b[0] = b[0], a[0]
            fa, fb = fb, fa
    if _sign(fb) == _sign(fa):
        if fa < 0.0:
            while _sign(fb) == _sign(fa) and a[0] != b[0]:
                if count[0] == 0:
                    return _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b[0])
                a[0] = b[0]
                fa = fb
                b[0] *= multiplier
                if b[0] > max_bound:
                    b[0] = max_bound
                fb = f(b[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
        else:
            while _sign(fb) == _sign(fa) and a[0] != b[0]:
                if abs(a[0]) < 2.2250738585072014e-308:
                    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                    return 0.0
                if count[0] == 0:
                    return _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a[0])
                b[0] = a[0]
                fb = fa
                a[0] = _div(a[0], multiplier)
                if a[0] < min_bound:
                    a[0] = min_bound
                fa = f(a[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    if fa == 0.0:
        return a[0]
    if fb == 0.0:
        return b[0]
    if a[0] == b[0]:
        return b[0]
    adjust_bounds((a, 0), (b, 0), tol)
    if a[0] < 2.2250738585072014e-308:
        a[0] = 2.2250738585072014e-308
    r = toms748_solve_4(_cp(f), a[0], b[0], fa, fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    if max_iter[0][max_iter[1]] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', r[0])
    return (r[0] + r[1])/2.0
def do_inverse_discrete_quantile_poisson(dist, p, comp, guess, multiplier, adder, tol, max_iter):
    from ...distributions.poisson import support_poisson
    function = 'boost::math::do_inverse_discrete_quantile<%1%>'
    f = distribution_quantile_finder_2(_cp(dist), p, comp)
    min_bound = 0.0
    max_bound = 0.0
    min_bound, max_bound = support_poisson(dist)
    if guess > max_bound:
        guess = max_bound
    if guess < min_bound:
        guess = min_bound
    fa = f(guess)
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    fb = fa
    a = [guess]
    b = [0.0]
    if fa == 0.0:
        return guess
    if guess < 10.0:
        b[0] = a[0]
        while a[0] < 10.0 and fa * fb >= 0.0:
            if fb <= 0.0:
                a[0] = b[0]
                b[0] = a[0] + 1.0
                if b[0] > max_bound:
                    b[0] = max_bound
                fb = f(b[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
                if fb == 0.0:
                    return b[0]
                if a[0] == b[0]:
                    return b[0]
            else:
                b[0] = a[0]
                a[0] = max(b[0] - 1.0, 0.0)
                if a[0] < min_bound:
                    a[0] = min_bound
                fa = f(a[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
                if fa == 0.0:
                    return a[0]
                if a[0] == b[0]:
                    return a[0]
    elif adder != 0.0 and a[0] + adder != a[0]:
        if fa < 0.0:
            b[0] = a[0] + adder
            if b[0] > max_bound:
                b[0] = max_bound
        else:
            b[0] = max(a[0] - adder, 0.0)
            if b[0] < min_bound:
                b[0] = min_bound
        fb = f(b[0])
        count[0] = (count[0] - 1) & 0xffffffffffffffff
        if fb == 0.0:
            return b[0]
        if count[0] != 0 and fa * fb >= 0.0:
            a[0] = b[0]
            fa = fb
            if fa < 0.0:
                b[0] = a[0] + adder
                if b[0] > max_bound:
                    b[0] = max_bound
            else:
                b[0] = max(a[0] - adder, 0.0)
                if b[0] < min_bound:
                    b[0] = min_bound
            fb = f(b[0])
            count[0] = (count[0] - 1) & 0xffffffffffffffff
        if a[0] > b[0]:
            a[0], b[0] = b[0], a[0]
            fa, fb = fb, fa
    if _sign(fb) == _sign(fa):
        if fa < 0.0:
            while _sign(fb) == _sign(fa) and a[0] != b[0]:
                if count[0] == 0:
                    return _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b[0])
                a[0] = b[0]
                fa = fb
                b[0] *= multiplier
                if b[0] > max_bound:
                    b[0] = max_bound
                fb = f(b[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
        else:
            while _sign(fb) == _sign(fa) and a[0] != b[0]:
                if abs(a[0]) < 2.2250738585072014e-308:
                    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                    return 0.0
                if count[0] == 0:
                    return _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a[0])
                b[0] = a[0]
                fb = fa
                a[0] = _div(a[0], multiplier)
                if a[0] < min_bound:
                    a[0] = min_bound
                fa = f(a[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    if fa == 0.0:
        return a[0]
    if fb == 0.0:
        return b[0]
    if a[0] == b[0]:
        return b[0]
    adjust_bounds((a, 0), (b, 0), tol)
    if a[0] < 2.2250738585072014e-308:
        a[0] = 2.2250738585072014e-308
    r = toms748_solve_6(_cp(f), a[0], b[0], fa, fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    if max_iter[0][max_iter[1]] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', r[0])
    return (r[0] + r[1])/2.0
def do_inverse_discrete_quantile_binomial(dist, p, comp, guess, multiplier, adder, tol, max_iter):
    from ...distributions.binomial import support_binomial
    function = 'boost::math::do_inverse_discrete_quantile<%1%>'
    f = distribution_quantile_finder_3(_cp(dist), p, comp)
    min_bound = 0.0
    max_bound = 0.0
    min_bound, max_bound = support_binomial(dist)
    if guess > max_bound:
        guess = max_bound
    if guess < min_bound:
        guess = min_bound
    fa = f(guess)
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    fb = fa
    a = [guess]
    b = [0.0]
    if fa == 0.0:
        return guess
    if guess < 10.0:
        b[0] = a[0]
        while a[0] < 10.0 and fa * fb >= 0.0:
            if fb <= 0.0:
                a[0] = b[0]
                b[0] = a[0] + 1.0
                if b[0] > max_bound:
                    b[0] = max_bound
                fb = f(b[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
                if fb == 0.0:
                    return b[0]
                if a[0] == b[0]:
                    return b[0]
            else:
                b[0] = a[0]
                a[0] = max(b[0] - 1.0, 0.0)
                if a[0] < min_bound:
                    a[0] = min_bound
                fa = f(a[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
                if fa == 0.0:
                    return a[0]
                if a[0] == b[0]:
                    return a[0]
    elif adder != 0.0 and a[0] + adder != a[0]:
        if fa < 0.0:
            b[0] = a[0] + adder
            if b[0] > max_bound:
                b[0] = max_bound
        else:
            b[0] = max(a[0] - adder, 0.0)
            if b[0] < min_bound:
                b[0] = min_bound
        fb = f(b[0])
        count[0] = (count[0] - 1) & 0xffffffffffffffff
        if fb == 0.0:
            return b[0]
        if count[0] != 0 and fa * fb >= 0.0:
            a[0] = b[0]
            fa = fb
            if fa < 0.0:
                b[0] = a[0] + adder
                if b[0] > max_bound:
                    b[0] = max_bound
            else:
                b[0] = max(a[0] - adder, 0.0)
                if b[0] < min_bound:
                    b[0] = min_bound
            fb = f(b[0])
            count[0] = (count[0] - 1) & 0xffffffffffffffff
        if a[0] > b[0]:
            a[0], b[0] = b[0], a[0]
            fa, fb = fb, fa
    if _sign(fb) == _sign(fa):
        if fa < 0.0:
            while _sign(fb) == _sign(fa) and a[0] != b[0]:
                if count[0] == 0:
                    return _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b[0])
                a[0] = b[0]
                fa = fb
                b[0] *= multiplier
                if b[0] > max_bound:
                    b[0] = max_bound
                fb = f(b[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
        else:
            while _sign(fb) == _sign(fa) and a[0] != b[0]:
                if abs(a[0]) < 2.2250738585072014e-308:
                    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                    return 0.0
                if count[0] == 0:
                    return _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a[0])
                b[0] = a[0]
                fb = fa
                a[0] = _div(a[0], multiplier)
                if a[0] < min_bound:
                    a[0] = min_bound
                fa = f(a[0])
                count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    if fa == 0.0:
        return a[0]
    if fb == 0.0:
        return b[0]
    if a[0] == b[0]:
        return b[0]
    adjust_bounds((a, 0), (b, 0), tol)
    if a[0] < 2.2250738585072014e-308:
        a[0] = 2.2250738585072014e-308
    r = toms748_solve_10(_cp(f), a[0], b[0], fa, fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    if max_iter[0][max_iter[1]] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', r[0])
    return (r[0] + r[1])/2.0
def discrete_quantile_residual_negative_binomial(d, k, p, c):
    from ...distributions.complement import complement
    from ...distributions.negative_binomial import cdf_negative_binomial, cdf_negative_binomial_complement, support_negative_binomial
    if k > support_negative_binomial(d)[1]:
        return p if c else 1.0 - p
    return p - cdf_negative_binomial_complement(complement(d, k)) if c else cdf_negative_binomial(d, k) - p
def discrete_quantile_residual_poisson(d, k, p, c):
    from ...distributions.complement import complement
    from ...distributions.poisson import cdf_poisson, cdf_poisson_complement, support_poisson
    if k > support_poisson(d)[1]:
        return p if c else 1.0 - p
    return p - cdf_poisson_complement(complement(d, k)) if c else cdf_poisson(d, k) - p
def discrete_quantile_residual_binomial(d, k, p, c):
    from ...distributions.binomial import cdf_binomial, cdf_binomial_complement, support_binomial
    from ...distributions.complement import complement
    if k > support_binomial(d)[1]:
        return p if c else 1.0 - p
    return p - cdf_binomial_complement(complement(d, k)) if c else cdf_binomial(d, k) - p
def discrete_quantile_residual_geometric(d, k, p, c):
    from ...distributions.complement import complement
    from ...distributions.geometric import cdf_geometric, cdf_geometric_complement, support_geometric
    if k > support_geometric(d)[1]:
        return p if c else 1.0 - p
    return p - cdf_geometric_complement(complement(d, k)) if c else cdf_geometric(d, k) - p
def discrete_quantile_residual_hypergeometric(d, k, p, c):
    from ...distributions.complement import complement
    from ...distributions.hypergeometric import cdf_hypergeometric_2, cdf_hypergeometric_complement_2, support_hypergeometric
    if k > float(support_hypergeometric(d)[1]):
        return p if c else 1.0 - p
    return p - cdf_hypergeometric_complement_2(complement(d, k)) if c else cdf_hypergeometric_2(d, k) - p
def discrete_quantile_passes_geometric(d, k, p, c, strict):
    r = discrete_quantile_residual_geometric(d, k, p, c)
    return r > 0.0 if strict else r >= 0.0
def discrete_quantile_passes_negative_binomial(d, k, p, c, strict):
    r = discrete_quantile_residual_negative_binomial(d, k, p, c)
    return r > 0.0 if strict else r >= 0.0
def discrete_quantile_passes_poisson(d, k, p, c, strict):
    r = discrete_quantile_residual_poisson(d, k, p, c)
    return r > 0.0 if strict else r >= 0.0
def discrete_quantile_passes_binomial(d, k, p, c, strict):
    r = discrete_quantile_residual_binomial(d, k, p, c)
    return r > 0.0 if strict else r >= 0.0
def discrete_quantile_passes_hypergeometric(d, k, p, c, strict):
    r = discrete_quantile_residual_hypergeometric(d, k, p, c)
    return r > 0.0 if strict else r >= 0.0
def first_passing_integer_geometric(d, k, p, c, strict, lo, hi):
    function = 'boost::math::quantile<%1%>(%1%, %1%)'
    if k < lo:
        k = lo
    if k > hi:
        k = hi
    if k + 1.0 == k:
        return k
    steps = 200
    pass_ = k
    fail = k
    step = 1.0
    if k == hi or discrete_quantile_passes_geometric(d, k, p, c, strict):
        while True:
            if pass_ == lo:
                return lo
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
            t = pass_ - step if pass_ - lo > step else lo
            if not discrete_quantile_passes_geometric(d, t, p, c, strict):
                fail = t
                break
            pass_ = t
            step *= 2.0
    else:
        while True:
            t2 = fail + step if hi - fail > step else hi
            if t2 == hi:
                pass_ = t2
                break
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', fail)
            if discrete_quantile_passes_geometric(d, t2, p, c, strict):
                pass_ = t2
                break
            fail = t2
            step *= 2.0
    while pass_ - fail > 1.0:
        if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
            return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
        mid = fail + _floor((pass_ - fail)/2.0)
        if discrete_quantile_passes_geometric(d, mid, p, c, strict):
            pass_ = mid
        else:
            fail = mid
    return pass_
def first_passing_integer_negative_binomial(d, k, p, c, strict, lo, hi):
    function = 'boost::math::quantile<%1%>(%1%, %1%)'
    if k < lo:
        k = lo
    if k > hi:
        k = hi
    if k + 1.0 == k:
        return k
    steps = 200
    pass_ = k
    fail = k
    step = 1.0
    if k == hi or discrete_quantile_passes_negative_binomial(d, k, p, c, strict):
        while True:
            if pass_ == lo:
                return lo
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
            t = pass_ - step if pass_ - lo > step else lo
            if not discrete_quantile_passes_negative_binomial(d, t, p, c, strict):
                fail = t
                break
            pass_ = t
            step *= 2.0
    else:
        while True:
            t2 = fail + step if hi - fail > step else hi
            if t2 == hi:
                pass_ = t2
                break
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', fail)
            if discrete_quantile_passes_negative_binomial(d, t2, p, c, strict):
                pass_ = t2
                break
            fail = t2
            step *= 2.0
    while pass_ - fail > 1.0:
        if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
            return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
        mid = fail + _floor((pass_ - fail)/2.0)
        if discrete_quantile_passes_negative_binomial(d, mid, p, c, strict):
            pass_ = mid
        else:
            fail = mid
    return pass_
def first_passing_integer_poisson(d, k, p, c, strict, lo, hi):
    function = 'boost::math::quantile<%1%>(%1%, %1%)'
    if k < lo:
        k = lo
    if k > hi:
        k = hi
    if k + 1.0 == k:
        return k
    steps = 200
    pass_ = k
    fail = k
    step = 1.0
    if k == hi or discrete_quantile_passes_poisson(d, k, p, c, strict):
        while True:
            if pass_ == lo:
                return lo
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
            t = pass_ - step if pass_ - lo > step else lo
            if not discrete_quantile_passes_poisson(d, t, p, c, strict):
                fail = t
                break
            pass_ = t
            step *= 2.0
    else:
        while True:
            t2 = fail + step if hi - fail > step else hi
            if t2 == hi:
                pass_ = t2
                break
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', fail)
            if discrete_quantile_passes_poisson(d, t2, p, c, strict):
                pass_ = t2
                break
            fail = t2
            step *= 2.0
    while pass_ - fail > 1.0:
        if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
            return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
        mid = fail + _floor((pass_ - fail)/2.0)
        if discrete_quantile_passes_poisson(d, mid, p, c, strict):
            pass_ = mid
        else:
            fail = mid
    return pass_
def first_passing_integer_binomial(d, k, p, c, strict, lo, hi):
    function = 'boost::math::quantile<%1%>(%1%, %1%)'
    if k < lo:
        k = lo
    if k > hi:
        k = hi
    if k + 1.0 == k:
        return k
    steps = 200
    pass_ = k
    fail = k
    step = 1.0
    if k == hi or discrete_quantile_passes_binomial(d, k, p, c, strict):
        while True:
            if pass_ == lo:
                return lo
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
            t = pass_ - step if pass_ - lo > step else lo
            if not discrete_quantile_passes_binomial(d, t, p, c, strict):
                fail = t
                break
            pass_ = t
            step *= 2.0
    else:
        while True:
            t2 = fail + step if hi - fail > step else hi
            if t2 == hi:
                pass_ = t2
                break
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', fail)
            if discrete_quantile_passes_binomial(d, t2, p, c, strict):
                pass_ = t2
                break
            fail = t2
            step *= 2.0
    while pass_ - fail > 1.0:
        if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
            return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
        mid = fail + _floor((pass_ - fail)/2.0)
        if discrete_quantile_passes_binomial(d, mid, p, c, strict):
            pass_ = mid
        else:
            fail = mid
    return pass_
def first_passing_integer_hypergeometric(d, k, p, c, strict, lo, hi):
    function = 'boost::math::quantile<%1%>(%1%, %1%)'
    if k < lo:
        k = lo
    if k > hi:
        k = hi
    if k + 1.0 == k:
        return k
    steps = 200
    pass_ = k
    fail = k
    step = 1.0
    if k == hi or discrete_quantile_passes_hypergeometric(d, k, p, c, strict):
        while True:
            if pass_ == lo:
                return lo
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
            t = pass_ - step if pass_ - lo > step else lo
            if not discrete_quantile_passes_hypergeometric(d, t, p, c, strict):
                fail = t
                break
            pass_ = t
            step *= 2.0
    else:
        while True:
            t2 = fail + step if hi - fail > step else hi
            if t2 == hi:
                pass_ = t2
                break
            if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
                return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', fail)
            if discrete_quantile_passes_hypergeometric(d, t2, p, c, strict):
                pass_ = t2
                break
            fail = t2
            step *= 2.0
    while pass_ - fail > 1.0:
        if (steps, steps := (steps - 1) & 0xffffffffffffffff)[0] == 0:
            return _raise_evaluation_error(function, 'Unable to settle the integer result, last value tried was %1%', pass_)
        mid = fail + _floor((pass_ - fail)/2.0)
        if discrete_quantile_passes_hypergeometric(d, mid, p, c, strict):
            pass_ = mid
        else:
            fail = mid
    return pass_
def round_to_ceil_geometric(d, result, p, c):
    from ...distributions.geometric import support_geometric
    lo = _ceil(support_geometric(d)[0])
    hi = _floor(support_geometric(d)[1]) + 1.0
    return first_passing_integer_geometric(d, _ceil(result), p, c, False, lo, hi)
def round_to_ceil_negative_binomial(d, result, p, c):
    from ...distributions.negative_binomial import support_negative_binomial
    lo = _ceil(support_negative_binomial(d)[0])
    hi = _floor(support_negative_binomial(d)[1]) + 1.0
    return first_passing_integer_negative_binomial(d, _ceil(result), p, c, False, lo, hi)
def round_to_ceil_poisson(d, result, p, c):
    from ...distributions.poisson import support_poisson
    lo = _ceil(support_poisson(d)[0])
    hi = _floor(support_poisson(d)[1]) + 1.0
    return first_passing_integer_poisson(d, _ceil(result), p, c, False, lo, hi)
def round_to_ceil_binomial(d, result, p, c):
    from ...distributions.binomial import support_binomial
    lo = _ceil(support_binomial(d)[0])
    hi = _floor(support_binomial(d)[1]) + 1.0
    return first_passing_integer_binomial(d, _ceil(result), p, c, False, lo, hi)
def round_to_ceil_hypergeometric(d, result, p, c):
    from ...distributions.hypergeometric import support_hypergeometric
    lo = _ceil(support_hypergeometric(d)[0])
    hi = _floor(support_hypergeometric(d)[1]) + 1.0
    return first_passing_integer_hypergeometric(d, _ceil(result), p, c, False, lo, hi)
def round_discrete_quantile_geometric(d, result, p, c):
    return round_to_ceil_geometric(d, result, p, c)
def round_discrete_quantile_hypergeometric(d, result, p, c):
    return round_to_ceil_hypergeometric(d, result, p, c)
def inverse_discrete_quantile_negative_binomial(dist, p, c, guess, multiplier, adder, max_iter):
    if discrete_quantile_residual_negative_binomial(dist, 0.0, p, c) >= 0.0:
        return 0.0
    return round_to_ceil_negative_binomial(dist, do_inverse_discrete_quantile_negative_binomial(dist, p, c, _ceil(guess), multiplier, adder, equal_ceil(), max_iter), p, c)
def inverse_discrete_quantile_poisson(dist, p, c, guess, multiplier, adder, max_iter):
    if discrete_quantile_residual_poisson(dist, 0.0, p, c) >= 0.0:
        return 0.0
    return round_to_ceil_poisson(dist, do_inverse_discrete_quantile_poisson(dist, p, c, _ceil(guess), multiplier, adder, equal_ceil(), max_iter), p, c)
def inverse_discrete_quantile_binomial(dist, p, c, guess, multiplier, adder, max_iter):
    if discrete_quantile_residual_binomial(dist, 0.0, p, c) >= 0.0:
        return 0.0
    return round_to_ceil_binomial(dist, do_inverse_discrete_quantile_binomial(dist, p, c, _ceil(guess), multiplier, adder, equal_ceil(), max_iter), p, c)

# names of other modules; imported last because the modules refer to each other
from ...distributions.binomial import cdf_binomial, cdf_binomial_complement
from ...distributions.complement import complement
from ...distributions.negative_binomial import cdf_negative_binomial, cdf_negative_binomial_complement
from ...distributions.poisson import cdf_poisson, cdf_poisson_complement
from ...tools.toms748_solve import equal_ceil, toms748_solve_10, toms748_solve_4, toms748_solve_6
