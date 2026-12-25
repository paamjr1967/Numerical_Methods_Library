"""digamma

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/digamma.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

P_172 = [0.08333333333333333, -0.008333333333333333, 0.003968253968253968, -0.004166666666666667, 0.007575757575757576, -0.021092796092796094, 0.08333333333333333, -0.4432598039215686]
P_173 = [0.25479851061131553, -0.3255503118680449, -0.6503185377089651, -0.28919126444774784, -0.04525132144873906, -0.002071332116774595]
Q_165 = [1.0, 2.076711702373047, 1.4606242909763516, 0.43593529692665967, 0.054151797245674226, 0.0021284987017821146, -5.578984132167551e-07]
_evaluator = None
def evaluator():
    global _evaluator
    if _evaluator is None:
        _evaluator = digamma_double_word()
    return _evaluator
def digamma_large_lim(_a):
    return 10
def digamma_imp_large(x):
    x -= 1.0
    result = _log(x)
    result += _div(1.0, 2.0 * x)
    z = _div(1.0, x * x)
    result -= z * evaluate_polynomial_6(P_172, z)
    return result
def digamma_imp_1_2(x):
    g = x - 1.4616321446374059
    g -= 3.309564688275257e-10
    g -= 9.016312093258695e-20
    r = _div(evaluate_polynomial_4(P_173, x - 1.0), evaluate_polynomial_5(Q_165, x - 1.0))
    result = g * 0.9955816268920898 + g * r
    return result
class digamma_double_word():
    def __init__(self):
        self.a = double_word_arithmetic().init()
        self.pi = double_word()
        self.ln2 = double_word()
        self.sine_series = series().init()
        self.cosine_series = series().init()
        self.atanh_series = series().init()
        self.bernoulli_series = series().init()
        self.roundoff = 0.0
        self.full = 0.0
        self.truncation = [0.0]*40
        self.roundoff = _ldexp(1.0, -53)
        self.full = self.roundoff/256.0
        sloppy = self.full
        drop = sloppy * self.roundoff
        one = _agg(double_word(), ('hi', 'lo'), (1.0, 0.0,))
        self.pi = _agg(double_word(), ('hi', 'lo'), (3.141592653589793, _sin(3.141592653589793),))
        factorial = _cp(one)
        bound = 1.0
        k = 0
        while bound > drop and k < 32:
            if k > 0:
                step = float(((2 * k - 1) & 0xffffffff) * (2 * k))
                factorial = double_word_arithmetic_negate(self.a.divide(factorial, step))
                bound *= _div(0.62, step)
            digamma_double_word_push(self.cosine_series, factorial)
            digamma_double_word_push(self.sine_series, self.a.divide(factorial, float(2 * k + 1)))
            k += 1
        bound = 1.0
        k2 = 0
        while bound > drop and k2 < 32:
            digamma_double_word_push(self.atanh_series, self.a.divide(one, float(2 * k2 + 1)))
            k2 += 1
            bound *= 0.0295
        self.ln2 = double_word_arithmetic_add(double_word_arithmetic_add(self.a.multiply_2(self.log_ratio(31.0, sloppy, drop), 7.0), self.a.multiply_2(self.log_ratio(49.0, sloppy, drop), 5.0)), self.a.multiply_2(self.log_ratio(161.0, sloppy, drop), 3.0))
        numerators = [1.0, -1.0, 1.0, -1.0, 1.0, -691.0, 1.0, -3617.0, 43867.0, -174611.0, 77683.0, -236364091.0, 657931.0, -3392780147.0, 1723168255201.0, -7709321041217.0, 151628697551.0]
        denominators = [12.0, 120.0, 252.0, 240.0, 132.0, 32760.0, 12.0, 8160.0, 14364.0, 6600.0, 276.0, 65520.0, 12.0, 3480.0, 85932.0, 16320.0, 12.0]
        for n in range(17):
            hi = numerators[n]
            numerator = _agg(double_word(), ('hi', 'lo'), (hi, numerators[n] - hi,))
            digamma_double_word_push(self.bernoulli_series, self.a.divide(numerator, denominators[n]))
        for w in range(1, 40):
            self.truncation[w] = 380879311253.0 * _pow(float(w), -36.0)
    def __call__(self, x, cancellation):
        wanted = _div(1.0, 4096.0 * cancellation)
        sloppy = wanted if wanted > self.full else self.full
        drop = sloppy * self.roundoff
        result = double_word_arithmetic_add(self.positive(double_word_arithmetic_two_sum(1.0, -x), sloppy, drop), self.reflection(x, sloppy, drop))
        return result.hi + result.lo
    def evaluate(self, s, z, sloppy, drop):
        size_of_z = abs(z.hi)
        split = s.size
        size = s.size
        power = 1.0
        k = 1
        while k < s.size:
            power *= size_of_z
            bound = power * s.sizes[k]
            if bound < sloppy and split == s.size:
                split = k
            if bound < drop:
                size = k
                break
            k += 1
        k2 = (size - 1) & 0xffffffff
        result = _cp(s.coefficients[k2])
        if k2 >= split:
            tail = result.hi
            while k2 > split:
                k2 = (k2 - 1) & 0xffffffff
                tail = tail * z.hi + s.coefficients[k2].hi
            result = _agg(double_word(), ('hi', 'lo'), (tail, 0.0,))
        while k2 > 0:
            k2 = (k2 - 1) & 0xffffffff
            result = double_word_arithmetic_add(self.a.multiply(result, z), s.coefficients[k2])
        return result
    def twice_atanh(self, s, sloppy, drop):
        half = self.a.multiply(s, self.evaluate(self.atanh_series, self.a.multiply(s, s), sloppy, drop))
        return _agg(double_word(), ('hi', 'lo'), (2.0 * half.hi, 2.0 * half.lo,))
    def log_ratio(self, odd, sloppy, drop):
        return self.twice_atanh(self.a.divide(_agg(double_word(), ('hi', 'lo'), (1.0, 0.0,)), odd), sloppy, drop)
    def log_of(self, v, sloppy, drop):
        e = [0]
        hi = _frexp(v.hi, (e, 0))
        if hi < 0.7071067811865476:
            hi *= 2.0
            e[0] -= 1
        m = _agg(double_word(), ('hi', 'lo'), (hi, v.lo * _div(hi, v.hi),))
        return double_word_arithmetic_add(self.twice_atanh(self.a.divide_2(double_word_arithmetic_add_2(m, -1.0), double_word_arithmetic_add_2(m, 1.0)), sloppy, drop), self.a.multiply_2(self.ln2, float(e[0])))
    def reflection(self, x, sloppy, drop):
        d = x
        if x <= -0.5:
            d = x - _floor(x)
            if d > 0.5:
                d -= 1.0
        r = abs(d)
        complement = r > 0.25
        t = self.a.multiply_2(self.pi, 0.5 - r if complement else r)
        t2 = self.a.multiply(t, t)
        s = self.a.multiply(t, self.evaluate(self.sine_series, t2, sloppy, drop))
        c = self.evaluate(self.cosine_series, t2, sloppy, drop)
        result = self.a.multiply(self.a.divide_2(s, c) if complement else self.a.divide_2(c, s), self.pi)
        return _cp(result) if d < 0.0 else double_word_arithmetic_negate(result)
    def positive(self, w, sloppy, drop):
        limit = 2
        while self.truncation[limit] > drop and limit < 39:
            limit += 1
        shift = _agg(double_word(), ('hi', 'lo'), (0.0, 0.0,))
        while w.hi < float(limit):
            shift = double_word_arithmetic_add(shift, self.reciprocal(w))
            w = double_word_arithmetic_add_2(w, 1.0)
        r = self.reciprocal(w)
        z = self.a.multiply(r, r)
        tail = double_word_arithmetic_add(self.a.multiply(self.evaluate(self.bernoulli_series, z, sloppy, drop), z), _agg(double_word(), ('hi', 'lo'), (r.hi/2.0, r.lo/2.0,)))
        return double_word_arithmetic_add(double_word_arithmetic_add(self.log_of(w, sloppy, drop), double_word_arithmetic_negate(tail)), double_word_arithmetic_negate(shift))
    def reciprocal(self, w):
        q = _div(1.0, w.hi)
        residual = double_word_arithmetic_add_2(self.a.multiply_2(w, -q), 1.0)
        return double_word_arithmetic_fast_two_sum(q, residual.hi * q)
class series():
    def __init__(self):
        self.coefficients = [double_word() for _ in range(32)]
        self.sizes = [0.0]*32
        self.size = 0
    def init(self):
        self.coefficients = [double_word() for _ in range(32)]
        self.size = 0
        self.sizes = [0.0]*32
        return self
def digamma_double_word_push(s, coefficient):
    s.coefficients[s.size] = _cp(coefficient)
    s.sizes[s.size] = abs(_div(coefficient.hi, s.coefficients[0].hi))
    s.size += 1
def digamma_by_double_word(x, cancellation):
    return evaluator()(x, cancellation)
def digamma_cancellation(x, result, largest):
    limit = 2.0
    return digamma_by_double_word(x, _div(largest, abs(result))) if abs(result) * 2.0 < largest else result
def digamma_imp(x):
    result = 0.0
    original = x
    if x <= -1.0:
        remainder = x - _floor(x)
        if remainder == 0.0:
            return _raise_pole_error('boost::math::digamma<%1%>(%1%)', None, x)
        x = 1.0 - x
        if remainder < 0.25:
            result = _div(-3.141592653589793, _tan(3.141592653589793 * remainder))
        elif remainder > 0.75:
            result = _div(3.141592653589793, _tan(3.141592653589793 * (1.0 - remainder)))
        else:
            result = -3.141592653589793 * _tan(3.141592653589793 * (0.5 - remainder))
    if x == 0.0:
        return _raise_pole_error('boost::math::digamma<%1%>(%1%)', None, x)
    reflection = result
    if x >= float(digamma_large_lim(None)):
        result += digamma_imp_large(x)
    else:
        while x > 2.0:
            x -= 1.0
            result += _div(1.0, x)
        while x < 1.0:
            result -= _div(1.0, x)
            x += 1.0
        result += digamma_imp_1_2(x)
    if original < 0.0:
        largest = abs(reflection if original <= -1.0 else _div(1.0, original))
        result = digamma_cancellation(original, result, largest)
    return result
def digamma(x):
    return checked_narrowing_cast(digamma_imp(x), 'boost::math::digamma<%1%>(%1%)')
def digamma_2(x):
    return digamma(x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..tools.compensated_arithmetic import double_word, double_word_arithmetic, double_word_arithmetic_add, double_word_arithmetic_add_2, double_word_arithmetic_fast_two_sum, double_word_arithmetic_negate, double_word_arithmetic_two_sum
from ..tools.rational import evaluate_polynomial_4, evaluate_polynomial_5, evaluate_polynomial_6
