"""Entry points of the translated Boost.Math library, used by the forms and by the calculator.  MIT License."""

from ._rt import *
from ._own import _own_prime_count, _own_prime_range

class RowVector():
    def __init__(self):
        self.d = []
class Matrix():
    def __init__(self):
        self.d = []
    def init(self, n):
        self.d = [0.0]*n
        return self
    def op_item(self, i):
        return (self.d, i)
    def resize(self, n):
        _resize(self.d, n, lambda: 0.0)
    def size(self):
        return _s64(len(self.d))
    def squaredNorm(self):
        s = 0.0
        i = 0
        while i < len(self.d):
            s += self.d[i] * self.d[i]
            i += 1
        return s
    def transpose(self):
        r = RowVector()
        r.d = _cp(self.d)
        return r
class Matrix_2():
    def __init__(self):
        self.n = 0
        self.m = 0
        self.d = []
    def init(self, a, b):
        self.n = a
        self.m = b
        self.d = [0.0]*(a * b)
        return self
    def transpose(self):
        r = Matrix_2().init(self.m, self.n)
        i = 0
        while i < self.n:
            j = 0
            while j < self.m:
                r.d[j * self.n + i] = self.d[i * self.m + j]
                j += 1
            i += 1
        return r
    def op_iadd(self, b):
        i = 0
        while i < len(self.d):
            self.d[i] += b.d[i]
            i += 1
        return self
def Matrix_Identity(a, b):
    r = Matrix_2().init(a, b)
    for i in range(a):
        r.d[i * b + i] = 1.0
    return r
def op_mul(a, v):
    r = _cp(v)
    i = 0
    while i < len(r.d):
        r.d[i] *= a
        i += 1
    return r
def op_add(a, b):
    r = _cp(a)
    i = 0
    while i < len(r.d):
        r.d[i] += b.d[i]
        i += 1
    return r
def op_mul_2(a, v):
    r = _cp(v)
    i = 0
    while i < len(r.d):
        r.d[i] *= a
        i += 1
    return r
def op_add_2(a, b):
    r = _cp(a)
    i = 0
    while i < len(r.d):
        r.d[i] += b.d[i]
        i += 1
    return r
def op_mul_3(a, b):
    n = len(a.d)
    m = len(b.d)
    r = Matrix_2().init(n, m)
    for i in range(n):
        for j in range(m):
            r.d[i * m + j] = a.d[i] * b.d[j]
    return r
def op_mul_4(a, v):
    r = Matrix().init(a.n)
    i = 0
    while i < a.n:
        s = 0.0
        j = 0
        while j < a.m:
            s += a.d[i * a.m + j] * v.d[j]
            j += 1
        r.d[i] = s
        i += 1
    return r
def op_lshift(o, _a):
    return o
class SelfAdjointEigenSolver():
    def __init__(self, C):
        self.V = Matrix_Identity(C.n, C.n)
        self.w = Matrix().init(C.n)
        self.ok = 2
        n = C.n
        a = _cp(C.d)
        for sweep in range(60):
            off = 0.0
            dia = 0.0
            for i in range(n):
                dia += a[i * n + i] * a[i * n + i]
                for j in range(i + 1, n):
                    off += a[i * n + j] * a[i * n + j]
            if not (off > dia * 1e-32):
                self.ok = 0
                break
            p = 0
            while p + 1 < n:
                for q in range(p + 1, n):
                    g = a[p * n + q]
                    if g == 0.0:
                        continue
                    h = _div(a[q * n + q] - a[p * n + p], 2.0 * g)
                    t = _div(1.0 if h >= 0.0 else -1.0, abs(h) + _sqrt(h * h + 1.0))
                    c = _div(1.0, _sqrt(t * t + 1.0))
                    s = t * c
                    for k in range(n):
                        x = a[k * n + p]
                        y = a[k * n + q]
                        a[k * n + p] = c * x - s * y
                        a[k * n + q] = s * x + c * y
                    for k2 in range(n):
                        x2 = a[p * n + k2]
                        y2 = a[q * n + k2]
                        a[p * n + k2] = c * x2 - s * y2
                        a[q * n + k2] = s * x2 + c * y2
                    for k3 in range(n):
                        x3 = self.V.d[k3 * n + p]
                        y3 = self.V.d[k3 * n + q]
                        self.V.d[k3 * n + p] = c * x3 - s * y3
                        self.V.d[k3 * n + q] = s * x3 + c * y3
                p += 1
        for i2 in range(n):
            self.w.d[i2] = a[i2 * n + i2]
    def info(self):
        return self.ok
    def eigenvectors(self):
        return self.V
    def eigenvalues(self):
        return _cp(self.w)
def cnt(x):
    if (not (x >= 0.0) or x != _floor(x)) or x > 4000000000.0:
        raise _domain_error('The parameters must be whole numbers, zero or positive')
    return _u32(x)
def lsign(z):
    from .special_functions.gamma import lgamma_3
    s = [0]
    lgamma_3(z, (s, 0))
    return float(s[0])
def kurt_arcsine(d, _a):
    from .distributions.arcsine import kurtosis_arcsine
    return kurtosis_arcsine(d)
def kurt_bernoulli(d, _a):
    from .distributions.bernoulli import kurtosis_bernoulli
    return kurtosis_bernoulli(d)
def kurt_beta(d, _a):
    from .distributions.beta import kurtosis_beta
    return kurtosis_beta(d)
def kurt_binomial(d, _a):
    from .distributions.binomial import kurtosis_binomial
    return kurtosis_binomial(d)
def kurt_cauchy(d, _a):
    from .distributions.cauchy import kurtosis_cauchy
    return kurtosis_cauchy(d)
def kurt_chi_squared(d, _a):
    from .distributions.chi_squared import kurtosis_chi_squared
    return kurtosis_chi_squared(d)
def kurt_exponential(d, _a):
    from .distributions.exponential import kurtosis_exponential
    return kurtosis_exponential(d)
def kurt_extreme_value(d, _a):
    from .distributions.extreme_value import kurtosis_extreme_value
    return kurtosis_extreme_value(d)
def kurt_fisher_f(d, _a):
    from .distributions.fisher_f import kurtosis_fisher_f
    return kurtosis_fisher_f(d)
def kurt_gamma(d, _a):
    from .distributions.gamma import kurtosis_gamma
    return kurtosis_gamma(d)
def kurt_generalized_extreme_value(d, _a):
    from .distributions.generalized_extreme_value import kurtosis_generalized_extreme_value
    return kurtosis_generalized_extreme_value(d)
def kurt_geometric(d, _a):
    from .distributions.geometric import kurtosis_geometric
    return kurtosis_geometric(d)
def kurt_holtsmark(d, _a):
    from .distributions.holtsmark import kurtosis_holtsmark
    return kurtosis_holtsmark(d)
def kurt_hyperexponential(d, _a):
    from .distributions.hyperexponential import kurtosis_hyperexponential
    return kurtosis_hyperexponential(d)
def kurt_hypergeometric(d, _a):
    from .distributions.hypergeometric import kurtosis_hypergeometric
    return kurtosis_hypergeometric(d)
def kurt_inverse_chi_squared(d, _a):
    from .distributions.inverse_chi_squared import kurtosis_inverse_chi_squared
    return kurtosis_inverse_chi_squared(d)
def kurt_inverse_gamma(d, _a):
    from .distributions.inverse_gamma import kurtosis_inverse_gamma
    return kurtosis_inverse_gamma(d)
def kurt_inverse_gaussian(d, _a):
    from .distributions.inverse_gaussian import kurtosis_inverse_gaussian
    return kurtosis_inverse_gaussian(d)
def kurt_kolmogorov_smirnov(d, _a):
    from .distributions.kolmogorov_smirnov import kurtosis_kolmogorov_smirnov
    return kurtosis_kolmogorov_smirnov(d)
def kurt_landau(d, _a):
    from .distributions.landau import kurtosis_landau
    return kurtosis_landau(d)
def kurt_laplace(d, _a):
    from .distributions.laplace import kurtosis_laplace
    return kurtosis_laplace(d)
def kurt_logistic(d, _a):
    from .distributions.logistic import kurtosis_logistic
    return kurtosis_logistic(d)
def kurt_lognormal(d, _a):
    from .distributions.lognormal import kurtosis_lognormal
    return kurtosis_lognormal(d)
def kurt_mapairy(d, _a):
    from .distributions.mapairy import kurtosis_mapairy
    return kurtosis_mapairy(d)
def kurt_negative_binomial(d, _a):
    from .distributions.negative_binomial import kurtosis_negative_binomial
    return kurtosis_negative_binomial(d)
def kurt_non_central_beta(d, _a):
    from .distributions.non_central_beta import kurtosis_non_central_beta
    return kurtosis_non_central_beta(d)
def kurt_non_central_chi_squared(d, _a):
    from .distributions.non_central_chi_squared import kurtosis_non_central_chi_squared
    return kurtosis_non_central_chi_squared(d)
def kurt_non_central_f(d, _a):
    from .distributions.non_central_f import kurtosis_non_central_f
    return kurtosis_non_central_f(d)
def kurt_non_central_t(d, _a):
    from .distributions.non_central_t import kurtosis_non_central_t
    return kurtosis_non_central_t(d)
def kurt_normal(d, _a):
    from .distributions.normal import kurtosis_normal
    return kurtosis_normal(d)
def kurt_pareto(d, _a):
    from .distributions.pareto import kurtosis_pareto
    return kurtosis_pareto(d)
def kurt_poisson(d, _a):
    from .distributions.poisson import kurtosis_poisson
    return kurtosis_poisson(d)
def kurt_rayleigh(d, _a):
    from .distributions.rayleigh import kurtosis_rayleigh
    return kurtosis_rayleigh(d)
def kurt_saspoint5(d, _a):
    from .distributions.saspoint5 import kurtosis_saspoint5
    return kurtosis_saspoint5(d)
def kurt_skew_normal(d, _a):
    from .distributions.skew_normal import kurtosis_skew_normal
    return kurtosis_skew_normal(d)
def kurt_students_t(d, _a):
    from .distributions.students_t import kurtosis_students_t
    return kurtosis_students_t(d)
def kurt_triangular(d, _a):
    from .distributions.triangular import kurtosis_triangular
    return kurtosis_triangular(d)
def kurt_uniform(d, _a):
    from .distributions.uniform import kurtosis_uniform
    return kurtosis_uniform(d)
def kurt_weibull(d, _a):
    from .distributions.weibull import kurtosis_weibull
    return kurtosis_weibull(d)
def kurt_von_mises(_a, _a2):
    return _nan
def kurt_excess_arcsine(d, _a):
    from .distributions.arcsine import kurtosis_excess_arcsine
    return kurtosis_excess_arcsine(d)
def kurt_excess_bernoulli(d, _a):
    from .distributions.bernoulli import kurtosis_excess_bernoulli
    return kurtosis_excess_bernoulli(d)
def kurt_excess_beta(d, _a):
    from .distributions.beta import kurtosis_excess_beta
    return kurtosis_excess_beta(d)
def kurt_excess_binomial(d, _a):
    from .distributions.binomial import kurtosis_excess_binomial
    return kurtosis_excess_binomial(d)
def kurt_excess_cauchy(d, _a):
    from .distributions.cauchy import kurtosis_excess_cauchy
    return kurtosis_excess_cauchy(d)
def kurt_excess_chi_squared(d, _a):
    from .distributions.chi_squared import kurtosis_excess_chi_squared
    return kurtosis_excess_chi_squared(d)
def kurt_excess_exponential(d, _a):
    from .distributions.exponential import kurtosis_excess_exponential
    return kurtosis_excess_exponential(d)
def kurt_excess_extreme_value(d, _a):
    from .distributions.extreme_value import kurtosis_excess_extreme_value
    return kurtosis_excess_extreme_value(d)
def kurt_excess_fisher_f(d, _a):
    from .distributions.fisher_f import kurtosis_excess_fisher_f
    return kurtosis_excess_fisher_f(d)
def kurt_excess_gamma(d, _a):
    from .distributions.gamma import kurtosis_excess_gamma
    return kurtosis_excess_gamma(d)
def kurt_excess_generalized_extreme_value(d, _a):
    from .distributions.generalized_extreme_value import kurtosis_excess_generalized_extreme_value
    return kurtosis_excess_generalized_extreme_value(d)
def kurt_excess_geometric(d, _a):
    from .distributions.geometric import kurtosis_excess_geometric
    return kurtosis_excess_geometric(d)
def kurt_excess_holtsmark(d, _a):
    from .distributions.holtsmark import kurtosis_excess_holtsmark
    return kurtosis_excess_holtsmark(d)
def kurt_excess_hyperexponential(d, _a):
    from .distributions.hyperexponential import kurtosis_excess_hyperexponential
    return kurtosis_excess_hyperexponential(d)
def kurt_excess_hypergeometric(d, _a):
    from .distributions.hypergeometric import kurtosis_excess_hypergeometric
    return kurtosis_excess_hypergeometric(d)
def kurt_excess_inverse_chi_squared(d, _a):
    from .distributions.inverse_chi_squared import kurtosis_excess_inverse_chi_squared
    return kurtosis_excess_inverse_chi_squared(d)
def kurt_excess_inverse_gamma(d, _a):
    from .distributions.inverse_gamma import kurtosis_excess_inverse_gamma
    return kurtosis_excess_inverse_gamma(d)
def kurt_excess_inverse_gaussian(d, _a):
    from .distributions.inverse_gaussian import kurtosis_excess_inverse_gaussian
    return kurtosis_excess_inverse_gaussian(d)
def kurt_excess_kolmogorov_smirnov(d, _a):
    from .distributions.kolmogorov_smirnov import kurtosis_excess_kolmogorov_smirnov
    return kurtosis_excess_kolmogorov_smirnov(d)
def kurt_excess_landau(d, _a):
    from .distributions.landau import kurtosis_excess_landau
    return kurtosis_excess_landau(d)
def kurt_excess_laplace(d, _a):
    from .distributions.laplace import kurtosis_excess_laplace
    return kurtosis_excess_laplace(d)
def kurt_excess_logistic(d, _a):
    from .distributions.logistic import kurtosis_excess_logistic
    return kurtosis_excess_logistic(d)
def kurt_excess_lognormal(d, _a):
    from .distributions.lognormal import kurtosis_excess_lognormal
    return kurtosis_excess_lognormal(d)
def kurt_excess_mapairy(d, _a):
    from .distributions.mapairy import kurtosis_excess_mapairy
    return kurtosis_excess_mapairy(d)
def kurt_excess_negative_binomial(d, _a):
    from .distributions.negative_binomial import kurtosis_excess_negative_binomial
    return kurtosis_excess_negative_binomial(d)
def kurt_excess_non_central_beta(d, _a):
    from .distributions.non_central_beta import kurtosis_excess_non_central_beta
    return kurtosis_excess_non_central_beta(d)
def kurt_excess_non_central_chi_squared(d, _a):
    from .distributions.non_central_chi_squared import kurtosis_excess_non_central_chi_squared
    return kurtosis_excess_non_central_chi_squared(d)
def kurt_excess_non_central_f(d, _a):
    from .distributions.non_central_f import kurtosis_excess_non_central_f
    return kurtosis_excess_non_central_f(d)
def kurt_excess_non_central_t(d, _a):
    from .distributions.non_central_t import kurtosis_excess_non_central_t
    return kurtosis_excess_non_central_t(d)
def kurt_excess_normal(d, _a):
    from .distributions.normal import kurtosis_excess_normal
    return kurtosis_excess_normal(d)
def kurt_excess_pareto(d, _a):
    from .distributions.pareto import kurtosis_excess_pareto
    return kurtosis_excess_pareto(d)
def kurt_excess_poisson(d, _a):
    from .distributions.poisson import kurtosis_excess_poisson
    return kurtosis_excess_poisson(d)
def kurt_excess_rayleigh(d, _a):
    from .distributions.rayleigh import kurtosis_excess_rayleigh
    return kurtosis_excess_rayleigh(d)
def kurt_excess_saspoint5(d, _a):
    from .distributions.saspoint5 import kurtosis_excess_saspoint5
    return kurtosis_excess_saspoint5(d)
def kurt_excess_skew_normal(d, _a):
    from .distributions.skew_normal import kurtosis_excess_skew_normal
    return kurtosis_excess_skew_normal(d)
def kurt_excess_students_t(d, _a):
    from .distributions.students_t import kurtosis_excess_students_t
    return kurtosis_excess_students_t(d)
def kurt_excess_triangular(d, _a):
    from .distributions.triangular import kurtosis_excess_triangular
    return kurtosis_excess_triangular(d)
def kurt_excess_uniform(d, _a):
    from .distributions.uniform import kurtosis_excess_uniform
    return kurtosis_excess_uniform(d)
def kurt_excess_weibull(d, _a):
    from .distributions.weibull import kurtosis_excess_weibull
    return kurtosis_excess_weibull(d)
def kurt_excess_von_mises(_a, _a2):
    return _nan
def bspl_n(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline, forward_cardinal_b_spline
    if kind == 0:
        return cardinal_b_spline(x)
    if kind == 3:
        return forward_cardinal_b_spline(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_2(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_2, forward_cardinal_b_spline_2
    if kind == 0:
        return cardinal_b_spline_2(x)
    if kind == 3:
        return forward_cardinal_b_spline_2(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_3(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_3, cardinal_b_spline_prime, forward_cardinal_b_spline_3
    if kind == 0:
        return cardinal_b_spline_3(x)
    if kind == 3:
        return forward_cardinal_b_spline_3(x)
    if kind == 1:
        return cardinal_b_spline_prime(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_4(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_4, cardinal_b_spline_double_prime, cardinal_b_spline_prime_2, forward_cardinal_b_spline_4
    if kind == 0:
        return cardinal_b_spline_4(x)
    if kind == 3:
        return forward_cardinal_b_spline_4(x)
    if kind == 1:
        return cardinal_b_spline_prime_2(x)
    if kind == 2:
        return cardinal_b_spline_double_prime(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_5(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_5, cardinal_b_spline_double_prime_2, cardinal_b_spline_prime_3, forward_cardinal_b_spline_5
    if kind == 0:
        return cardinal_b_spline_5(x)
    if kind == 3:
        return forward_cardinal_b_spline_5(x)
    if kind == 1:
        return cardinal_b_spline_prime_3(x)
    if kind == 2:
        return cardinal_b_spline_double_prime_2(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_6(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_6, cardinal_b_spline_double_prime_3, cardinal_b_spline_prime_4, forward_cardinal_b_spline_6
    if kind == 0:
        return cardinal_b_spline_6(x)
    if kind == 3:
        return forward_cardinal_b_spline_6(x)
    if kind == 1:
        return cardinal_b_spline_prime_4(x)
    if kind == 2:
        return cardinal_b_spline_double_prime_3(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_7(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_7, cardinal_b_spline_double_prime_4, cardinal_b_spline_prime_5, forward_cardinal_b_spline_7
    if kind == 0:
        return cardinal_b_spline_7(x)
    if kind == 3:
        return forward_cardinal_b_spline_7(x)
    if kind == 1:
        return cardinal_b_spline_prime_5(x)
    if kind == 2:
        return cardinal_b_spline_double_prime_4(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_8(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_8, cardinal_b_spline_double_prime_5, cardinal_b_spline_prime_6, forward_cardinal_b_spline_8
    if kind == 0:
        return cardinal_b_spline_8(x)
    if kind == 3:
        return forward_cardinal_b_spline_8(x)
    if kind == 1:
        return cardinal_b_spline_prime_6(x)
    if kind == 2:
        return cardinal_b_spline_double_prime_5(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_9(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_9, cardinal_b_spline_double_prime_6, cardinal_b_spline_prime_7, forward_cardinal_b_spline_9
    if kind == 0:
        return cardinal_b_spline_9(x)
    if kind == 3:
        return forward_cardinal_b_spline_9(x)
    if kind == 1:
        return cardinal_b_spline_prime_7(x)
    if kind == 2:
        return cardinal_b_spline_double_prime_6(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_10(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_10, cardinal_b_spline_double_prime_7, cardinal_b_spline_prime_8, forward_cardinal_b_spline_10
    if kind == 0:
        return cardinal_b_spline_10(x)
    if kind == 3:
        return forward_cardinal_b_spline_10(x)
    if kind == 1:
        return cardinal_b_spline_prime_8(x)
    if kind == 2:
        return cardinal_b_spline_double_prime_7(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl_n_11(kind, x):
    from .special_functions.cardinal_b_spline import cardinal_b_spline_11, cardinal_b_spline_double_prime_8, cardinal_b_spline_prime_9, forward_cardinal_b_spline_11
    if kind == 0:
        return cardinal_b_spline_11(x)
    if kind == 3:
        return forward_cardinal_b_spline_11(x)
    if kind == 1:
        return cardinal_b_spline_prime_9(x)
    if kind == 2:
        return cardinal_b_spline_double_prime_8(x)
    raise _domain_error('The degree is too small for this derivative')
def bspl(n, kind, x):
    if n == 0:
        return bspl_n(kind, x)
    elif n == 1:
        return bspl_n_2(kind, x)
    elif n == 2:
        return bspl_n_3(kind, x)
    elif n == 3:
        return bspl_n_4(kind, x)
    elif n == 4:
        return bspl_n_5(kind, x)
    elif n == 5:
        return bspl_n_6(kind, x)
    elif n == 6:
        return bspl_n_7(kind, x)
    elif n == 7:
        return bspl_n_8(kind, x)
    elif n == 8:
        return bspl_n_9(kind, x)
    elif n == 9:
        return bspl_n_10(kind, x)
    elif n == 10:
        return bspl_n_11(kind, x)
    raise _domain_error('The degree must be from 0 to 10')
def hyper(p1, l1, p2, l2):
    from .distributions.hyperexponential import hyperexponential_distribution
    p = [p1, p2]
    l = [l1, l2]
    return hyperexponential_distribution().init(p, l)
def attempt(f):
    try:
        return f()
    except _std_exception:
        return _nan
def describe_arcsine(d, points, discrete):
    from .distributions.arcsine import cdf_arcsine, mean_arcsine, median_arcsine, mode_arcsine, pdf_arcsine, quantile_arcsine, quantile_arcsine_complement, skewness_arcsine, support_arcsine, variance_arcsine
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_arcsine
    r = []
    s = []
    s.append(attempt((lambda: mean_arcsine(d))))
    s.append(attempt((lambda: median_arcsine(d))))
    s.append(attempt((lambda: mode_arcsine(d))))
    s.append(attempt((lambda: standard_deviation_arcsine(d))))
    s.append(attempt((lambda: variance_arcsine(d))))
    s.append(attempt((lambda: skewness_arcsine(d))))
    s.append(attempt((lambda: kurt_arcsine(d, 0))))
    s.append(attempt((lambda: kurt_excess_arcsine(d, 0))))
    s.append(attempt((lambda: support_arcsine(d)[0])))
    s.append(attempt((lambda: support_arcsine(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_arcsine(d, 0.001)))
    b = attempt((lambda: quantile_arcsine_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_arcsine(d, 0.05)))
        e = attempt((lambda: quantile_arcsine(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_arcsine(d, x))))
        q.append(attempt((lambda: cdf_arcsine(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_bernoulli(d, points, discrete):
    from .distributions.bernoulli import cdf_bernoulli, mean_bernoulli, mode_bernoulli, pdf_bernoulli, quantile_bernoulli, quantile_bernoulli_complement, skewness_bernoulli, support_bernoulli, variance_bernoulli
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_bernoulli, standard_deviation_bernoulli
    r = []
    s = []
    s.append(attempt((lambda: mean_bernoulli(d))))
    s.append(attempt((lambda: median_bernoulli(d))))
    s.append(attempt((lambda: mode_bernoulli(d))))
    s.append(attempt((lambda: standard_deviation_bernoulli(d))))
    s.append(attempt((lambda: variance_bernoulli(d))))
    s.append(attempt((lambda: skewness_bernoulli(d))))
    s.append(attempt((lambda: kurt_bernoulli(d, 0))))
    s.append(attempt((lambda: kurt_excess_bernoulli(d, 0))))
    s.append(attempt((lambda: support_bernoulli(d)[0])))
    s.append(attempt((lambda: support_bernoulli(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_bernoulli(d, 0.001)))
    b = attempt((lambda: quantile_bernoulli_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_bernoulli(d, 0.05)))
        e = attempt((lambda: quantile_bernoulli(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_bernoulli(d, x))))
        q.append(attempt((lambda: cdf_bernoulli(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_beta(d, points, discrete):
    from .distributions.beta import cdf_beta, mean_beta, mode_beta, pdf_beta, quantile_beta, quantile_beta_complement, skewness_beta, support_beta, variance_beta
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_beta, standard_deviation_beta
    r = []
    s = []
    s.append(attempt((lambda: mean_beta(d))))
    s.append(attempt((lambda: median_beta(d))))
    s.append(attempt((lambda: mode_beta(d))))
    s.append(attempt((lambda: standard_deviation_beta(d))))
    s.append(attempt((lambda: variance_beta(d))))
    s.append(attempt((lambda: skewness_beta(d))))
    s.append(attempt((lambda: kurt_beta(d, 0))))
    s.append(attempt((lambda: kurt_excess_beta(d, 0))))
    s.append(attempt((lambda: support_beta(d)[0])))
    s.append(attempt((lambda: support_beta(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_beta(d, 0.001)))
    b = attempt((lambda: quantile_beta_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_beta(d, 0.05)))
        e = attempt((lambda: quantile_beta(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_beta(d, x))))
        q.append(attempt((lambda: cdf_beta(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_binomial(d, points, discrete):
    from .distributions.binomial import cdf_binomial, mean_binomial, median_binomial, mode_binomial, pdf_binomial, quantile_binomial, quantile_binomial_complement, skewness_binomial, support_binomial, variance_binomial
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_binomial
    r = []
    s = []
    s.append(attempt((lambda: mean_binomial(d))))
    s.append(attempt((lambda: median_binomial(d))))
    s.append(attempt((lambda: mode_binomial(d))))
    s.append(attempt((lambda: standard_deviation_binomial(d))))
    s.append(attempt((lambda: variance_binomial(d))))
    s.append(attempt((lambda: skewness_binomial(d))))
    s.append(attempt((lambda: kurt_binomial(d, 0))))
    s.append(attempt((lambda: kurt_excess_binomial(d, 0))))
    s.append(attempt((lambda: support_binomial(d)[0])))
    s.append(attempt((lambda: support_binomial(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_binomial(d, 0.001)))
    b = attempt((lambda: quantile_binomial_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_binomial(d, 0.05)))
        e = attempt((lambda: quantile_binomial(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_binomial(d, x))))
        q.append(attempt((lambda: cdf_binomial(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_cauchy(d, points, discrete):
    from .distributions.cauchy import cdf_cauchy, mean_cauchy, median_cauchy, mode_cauchy, pdf_cauchy, quantile_cauchy, quantile_cauchy_complement, skewness_cauchy, support_cauchy, variance_cauchy
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_cauchy
    r = []
    s = []
    s.append(attempt((lambda: mean_cauchy(d))))
    s.append(attempt((lambda: median_cauchy(d))))
    s.append(attempt((lambda: mode_cauchy(d))))
    s.append(attempt((lambda: standard_deviation_cauchy(d))))
    s.append(attempt((lambda: variance_cauchy(d))))
    s.append(attempt((lambda: skewness_cauchy(d))))
    s.append(attempt((lambda: kurt_cauchy(d, 0))))
    s.append(attempt((lambda: kurt_excess_cauchy(d, 0))))
    s.append(attempt((lambda: support_cauchy(d)[0])))
    s.append(attempt((lambda: support_cauchy(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_cauchy(d, 0.001)))
    b = attempt((lambda: quantile_cauchy_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_cauchy(d, 0.05)))
        e = attempt((lambda: quantile_cauchy(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_cauchy(d, x))))
        q.append(attempt((lambda: cdf_cauchy(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_chi_squared(d, points, discrete):
    from .distributions.chi_squared import cdf_chi_squared, mean_chi_squared, mode_chi_squared, pdf_chi_squared, quantile_chi_squared, quantile_chi_squared_complement, skewness_chi_squared, support_chi_squared, variance_chi_squared
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_chi_squared, standard_deviation_chi_squared
    r = []
    s = []
    s.append(attempt((lambda: mean_chi_squared(d))))
    s.append(attempt((lambda: median_chi_squared(d))))
    s.append(attempt((lambda: mode_chi_squared(d))))
    s.append(attempt((lambda: standard_deviation_chi_squared(d))))
    s.append(attempt((lambda: variance_chi_squared(d))))
    s.append(attempt((lambda: skewness_chi_squared(d))))
    s.append(attempt((lambda: kurt_chi_squared(d, 0))))
    s.append(attempt((lambda: kurt_excess_chi_squared(d, 0))))
    s.append(attempt((lambda: support_chi_squared(d)[0])))
    s.append(attempt((lambda: support_chi_squared(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_chi_squared(d, 0.001)))
    b = attempt((lambda: quantile_chi_squared_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_chi_squared(d, 0.05)))
        e = attempt((lambda: quantile_chi_squared(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_chi_squared(d, x))))
        q.append(attempt((lambda: cdf_chi_squared(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_exponential(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import variance_exponential
    from .distributions.exponential import cdf_exponential, mean_exponential, median_exponential, mode_exponential, pdf_exponential, quantile_exponential, quantile_exponential_complement, skewness_exponential, standard_deviation_exponential, support_exponential
    r = []
    s = []
    s.append(attempt((lambda: mean_exponential(d))))
    s.append(attempt((lambda: median_exponential(d))))
    s.append(attempt((lambda: mode_exponential(d))))
    s.append(attempt((lambda: standard_deviation_exponential(d))))
    s.append(attempt((lambda: variance_exponential(d))))
    s.append(attempt((lambda: skewness_exponential(d))))
    s.append(attempt((lambda: kurt_exponential(d, 0))))
    s.append(attempt((lambda: kurt_excess_exponential(d, 0))))
    s.append(attempt((lambda: support_exponential(d)[0])))
    s.append(attempt((lambda: support_exponential(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_exponential(d, 0.001)))
    b = attempt((lambda: quantile_exponential_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_exponential(d, 0.05)))
        e = attempt((lambda: quantile_exponential(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_exponential(d, x))))
        q.append(attempt((lambda: cdf_exponential(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_extreme_value(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import variance_extreme_value
    from .distributions.extreme_value import cdf_extreme_value, mean_extreme_value, median_extreme_value, mode_extreme_value, pdf_extreme_value, quantile_extreme_value, quantile_extreme_value_complement, skewness_extreme_value, standard_deviation_extreme_value, support_extreme_value
    r = []
    s = []
    s.append(attempt((lambda: mean_extreme_value(d))))
    s.append(attempt((lambda: median_extreme_value(d))))
    s.append(attempt((lambda: mode_extreme_value(d))))
    s.append(attempt((lambda: standard_deviation_extreme_value(d))))
    s.append(attempt((lambda: variance_extreme_value(d))))
    s.append(attempt((lambda: skewness_extreme_value(d))))
    s.append(attempt((lambda: kurt_extreme_value(d, 0))))
    s.append(attempt((lambda: kurt_excess_extreme_value(d, 0))))
    s.append(attempt((lambda: support_extreme_value(d)[0])))
    s.append(attempt((lambda: support_extreme_value(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_extreme_value(d, 0.001)))
    b = attempt((lambda: quantile_extreme_value_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_extreme_value(d, 0.05)))
        e = attempt((lambda: quantile_extreme_value(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_extreme_value(d, x))))
        q.append(attempt((lambda: cdf_extreme_value(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_fisher_f(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_fisher_f, standard_deviation_fisher_f
    from .distributions.fisher_f import cdf_fisher_f, mean_fisher_f, mode_fisher_f, pdf_fisher_f, quantile_fisher_f, quantile_fisher_f_complement, skewness_fisher_f, support_fisher_f, variance_fisher_f
    r = []
    s = []
    s.append(attempt((lambda: mean_fisher_f(d))))
    s.append(attempt((lambda: median_fisher_f(d))))
    s.append(attempt((lambda: mode_fisher_f(d))))
    s.append(attempt((lambda: standard_deviation_fisher_f(d))))
    s.append(attempt((lambda: variance_fisher_f(d))))
    s.append(attempt((lambda: skewness_fisher_f(d))))
    s.append(attempt((lambda: kurt_fisher_f(d, 0))))
    s.append(attempt((lambda: kurt_excess_fisher_f(d, 0))))
    s.append(attempt((lambda: support_fisher_f(d)[0])))
    s.append(attempt((lambda: support_fisher_f(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_fisher_f(d, 0.001)))
    b = attempt((lambda: quantile_fisher_f_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_fisher_f(d, 0.05)))
        e = attempt((lambda: quantile_fisher_f(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_fisher_f(d, x))))
        q.append(attempt((lambda: cdf_fisher_f(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_gamma(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_gamma, standard_deviation_gamma
    from .distributions.gamma import cdf_gamma, mean_gamma, mode_gamma, pdf_gamma, quantile_gamma, quantile_gamma_complement, skewness_gamma, support_gamma, variance_gamma
    r = []
    s = []
    s.append(attempt((lambda: mean_gamma(d))))
    s.append(attempt((lambda: median_gamma(d))))
    s.append(attempt((lambda: mode_gamma(d))))
    s.append(attempt((lambda: standard_deviation_gamma(d))))
    s.append(attempt((lambda: variance_gamma(d))))
    s.append(attempt((lambda: skewness_gamma(d))))
    s.append(attempt((lambda: kurt_gamma(d, 0))))
    s.append(attempt((lambda: kurt_excess_gamma(d, 0))))
    s.append(attempt((lambda: support_gamma(d)[0])))
    s.append(attempt((lambda: support_gamma(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_gamma(d, 0.001)))
    b = attempt((lambda: quantile_gamma_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_gamma(d, 0.05)))
        e = attempt((lambda: quantile_gamma(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_gamma(d, x))))
        q.append(attempt((lambda: cdf_gamma(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_generalized_extreme_value(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.generalized_extreme_value import cdf_generalized_extreme_value, mean_generalized_extreme_value, median_generalized_extreme_value, mode_generalized_extreme_value, pdf_generalized_extreme_value, quantile_generalized_extreme_value, quantile_generalized_extreme_value_complement, skewness_generalized_extreme_value, standard_deviation_generalized_extreme_value, support_generalized_extreme_value, variance_generalized_extreme_value
    r = []
    s = []
    s.append(attempt((lambda: mean_generalized_extreme_value(d))))
    s.append(attempt((lambda: median_generalized_extreme_value(d))))
    s.append(attempt((lambda: mode_generalized_extreme_value(d))))
    s.append(attempt((lambda: standard_deviation_generalized_extreme_value(d))))
    s.append(attempt((lambda: variance_generalized_extreme_value(d))))
    s.append(attempt((lambda: skewness_generalized_extreme_value(d))))
    s.append(attempt((lambda: kurt_generalized_extreme_value(d, 0))))
    s.append(attempt((lambda: kurt_excess_generalized_extreme_value(d, 0))))
    s.append(attempt((lambda: support_generalized_extreme_value(d)[0])))
    s.append(attempt((lambda: support_generalized_extreme_value(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_generalized_extreme_value(d, 0.001)))
    b = attempt((lambda: quantile_generalized_extreme_value_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_generalized_extreme_value(d, 0.05)))
        e = attempt((lambda: quantile_generalized_extreme_value(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_generalized_extreme_value(d, x))))
        q.append(attempt((lambda: cdf_generalized_extreme_value(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_geometric(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_geometric, standard_deviation_geometric
    from .distributions.geometric import cdf_geometric, mean_geometric, mode_geometric, pdf_geometric, quantile_geometric, quantile_geometric_complement, skewness_geometric, support_geometric, variance_geometric
    r = []
    s = []
    s.append(attempt((lambda: mean_geometric(d))))
    s.append(attempt((lambda: median_geometric(d))))
    s.append(attempt((lambda: mode_geometric(d))))
    s.append(attempt((lambda: standard_deviation_geometric(d))))
    s.append(attempt((lambda: variance_geometric(d))))
    s.append(attempt((lambda: skewness_geometric(d))))
    s.append(attempt((lambda: kurt_geometric(d, 0))))
    s.append(attempt((lambda: kurt_excess_geometric(d, 0))))
    s.append(attempt((lambda: support_geometric(d)[0])))
    s.append(attempt((lambda: support_geometric(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_geometric(d, 0.001)))
    b = attempt((lambda: quantile_geometric_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_geometric(d, 0.05)))
        e = attempt((lambda: quantile_geometric(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_geometric(d, x))))
        q.append(attempt((lambda: cdf_geometric(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_holtsmark(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_holtsmark
    from .distributions.holtsmark import cdf_holtsmark, mean_holtsmark, median_holtsmark, mode_holtsmark, pdf_holtsmark, quantile_holtsmark, quantile_holtsmark_complement, skewness_holtsmark, support_holtsmark, variance_holtsmark
    r = []
    s = []
    s.append(attempt((lambda: mean_holtsmark(d))))
    s.append(attempt((lambda: median_holtsmark(d))))
    s.append(attempt((lambda: mode_holtsmark(d))))
    s.append(attempt((lambda: standard_deviation_holtsmark(d))))
    s.append(attempt((lambda: variance_holtsmark(d))))
    s.append(attempt((lambda: skewness_holtsmark(d))))
    s.append(attempt((lambda: kurt_holtsmark(d, 0))))
    s.append(attempt((lambda: kurt_excess_holtsmark(d, 0))))
    s.append(attempt((lambda: support_holtsmark(d)[0])))
    s.append(attempt((lambda: support_holtsmark(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_holtsmark(d, 0.001)))
    b = attempt((lambda: quantile_holtsmark_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_holtsmark(d, 0.05)))
        e = attempt((lambda: quantile_holtsmark(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_holtsmark(d, x))))
        q.append(attempt((lambda: cdf_holtsmark(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_hyperexponential(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_hyperexponential, standard_deviation_hyperexponential
    from .distributions.hyperexponential import cdf_hyperexponential, mean_hyperexponential, mode_hyperexponential, pdf_hyperexponential, quantile_hyperexponential, quantile_hyperexponential_complement, skewness_hyperexponential, support_hyperexponential, variance_hyperexponential
    r = []
    s = []
    s.append(attempt((lambda: mean_hyperexponential(d))))
    s.append(attempt((lambda: median_hyperexponential(d))))
    s.append(attempt((lambda: mode_hyperexponential(d))))
    s.append(attempt((lambda: standard_deviation_hyperexponential(d))))
    s.append(attempt((lambda: variance_hyperexponential(d))))
    s.append(attempt((lambda: skewness_hyperexponential(d))))
    s.append(attempt((lambda: kurt_hyperexponential(d, 0))))
    s.append(attempt((lambda: kurt_excess_hyperexponential(d, 0))))
    s.append(attempt((lambda: support_hyperexponential(d)[0])))
    s.append(attempt((lambda: support_hyperexponential(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_hyperexponential(d, 0.001)))
    b = attempt((lambda: quantile_hyperexponential_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_hyperexponential(d, 0.05)))
        e = attempt((lambda: quantile_hyperexponential(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_hyperexponential(d, x))))
        q.append(attempt((lambda: cdf_hyperexponential(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_hypergeometric(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_hypergeometric, standard_deviation_hypergeometric
    from .distributions.hypergeometric import cdf_hypergeometric_2, mean_hypergeometric, mode_hypergeometric, pdf_hypergeometric_2, quantile_hypergeometric, quantile_hypergeometric_complement, skewness_hypergeometric, support_hypergeometric, variance_hypergeometric
    r = []
    s = []
    s.append(attempt((lambda: mean_hypergeometric(d))))
    s.append(attempt((lambda: median_hypergeometric(d))))
    s.append(attempt((lambda: mode_hypergeometric(d))))
    s.append(attempt((lambda: standard_deviation_hypergeometric(d))))
    s.append(attempt((lambda: variance_hypergeometric(d))))
    s.append(attempt((lambda: skewness_hypergeometric(d))))
    s.append(attempt((lambda: kurt_hypergeometric(d, 0))))
    s.append(attempt((lambda: kurt_excess_hypergeometric(d, 0))))
    s.append(attempt((lambda: float(support_hypergeometric(d)[0]))))
    s.append(attempt((lambda: float(support_hypergeometric(d)[1]))))
    r.append(_cp(s))
    a = attempt((lambda: quantile_hypergeometric(d, 0.001)))
    b = attempt((lambda: quantile_hypergeometric_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_hypergeometric(d, 0.05)))
        e = attempt((lambda: quantile_hypergeometric(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_hypergeometric_2(d, x))))
        q.append(attempt((lambda: cdf_hypergeometric_2(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_inverse_chi_squared(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_inverse_chi_squared, standard_deviation_inverse_chi_squared
    from .distributions.inverse_chi_squared import cdf_inverse_chi_squared, mean_inverse_chi_squared, mode_inverse_chi_squared, pdf_inverse_chi_squared, quantile_inverse_chi_squared, quantile_inverse_chi_squared_complement, skewness_inverse_chi_squared, support_inverse_chi_squared, variance_inverse_chi_squared
    r = []
    s = []
    s.append(attempt((lambda: mean_inverse_chi_squared(d))))
    s.append(attempt((lambda: median_inverse_chi_squared(d))))
    s.append(attempt((lambda: mode_inverse_chi_squared(d))))
    s.append(attempt((lambda: standard_deviation_inverse_chi_squared(d))))
    s.append(attempt((lambda: variance_inverse_chi_squared(d))))
    s.append(attempt((lambda: skewness_inverse_chi_squared(d))))
    s.append(attempt((lambda: kurt_inverse_chi_squared(d, 0))))
    s.append(attempt((lambda: kurt_excess_inverse_chi_squared(d, 0))))
    s.append(attempt((lambda: support_inverse_chi_squared(d)[0])))
    s.append(attempt((lambda: support_inverse_chi_squared(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_inverse_chi_squared(d, 0.001)))
    b = attempt((lambda: quantile_inverse_chi_squared_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_inverse_chi_squared(d, 0.05)))
        e = attempt((lambda: quantile_inverse_chi_squared(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_inverse_chi_squared(d, x))))
        q.append(attempt((lambda: cdf_inverse_chi_squared(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_inverse_gamma(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_inverse_gamma, standard_deviation_inverse_gamma
    from .distributions.inverse_gamma import cdf_inverse_gamma, mean_inverse_gamma, mode_inverse_gamma, pdf_inverse_gamma, quantile_inverse_gamma, quantile_inverse_gamma_complement, skewness_inverse_gamma, support_inverse_gamma, variance_inverse_gamma
    r = []
    s = []
    s.append(attempt((lambda: mean_inverse_gamma(d))))
    s.append(attempt((lambda: median_inverse_gamma(d))))
    s.append(attempt((lambda: mode_inverse_gamma(d))))
    s.append(attempt((lambda: standard_deviation_inverse_gamma(d))))
    s.append(attempt((lambda: variance_inverse_gamma(d))))
    s.append(attempt((lambda: skewness_inverse_gamma(d))))
    s.append(attempt((lambda: kurt_inverse_gamma(d, 0))))
    s.append(attempt((lambda: kurt_excess_inverse_gamma(d, 0))))
    s.append(attempt((lambda: support_inverse_gamma(d)[0])))
    s.append(attempt((lambda: support_inverse_gamma(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_inverse_gamma(d, 0.001)))
    b = attempt((lambda: quantile_inverse_gamma_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_inverse_gamma(d, 0.05)))
        e = attempt((lambda: quantile_inverse_gamma(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_inverse_gamma(d, x))))
        q.append(attempt((lambda: cdf_inverse_gamma(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_inverse_gaussian(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_inverse_gaussian, variance_inverse_gaussian
    from .distributions.inverse_gaussian import cdf_inverse_gaussian, mean_inverse_gaussian, mode_inverse_gaussian, pdf_inverse_gaussian, quantile_inverse_gaussian, quantile_inverse_gaussian_complement, skewness_inverse_gaussian, standard_deviation_inverse_gaussian, support_inverse_gaussian
    r = []
    s = []
    s.append(attempt((lambda: mean_inverse_gaussian(d))))
    s.append(attempt((lambda: median_inverse_gaussian(d))))
    s.append(attempt((lambda: mode_inverse_gaussian(d))))
    s.append(attempt((lambda: standard_deviation_inverse_gaussian(d))))
    s.append(attempt((lambda: variance_inverse_gaussian(d))))
    s.append(attempt((lambda: skewness_inverse_gaussian(d))))
    s.append(attempt((lambda: kurt_inverse_gaussian(d, 0))))
    s.append(attempt((lambda: kurt_excess_inverse_gaussian(d, 0))))
    s.append(attempt((lambda: support_inverse_gaussian(d)[0])))
    s.append(attempt((lambda: support_inverse_gaussian(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_inverse_gaussian(d, 0.001)))
    b = attempt((lambda: quantile_inverse_gaussian_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_inverse_gaussian(d, 0.05)))
        e = attempt((lambda: quantile_inverse_gaussian(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_inverse_gaussian(d, x))))
        q.append(attempt((lambda: cdf_inverse_gaussian(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_kolmogorov_smirnov(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_kolmogorov_smirnov
    from .distributions.kolmogorov_smirnov import cdf_kolmogorov_smirnov, mean_kolmogorov_smirnov, median_kolmogorov_smirnov, mode_kolmogorov_smirnov, pdf_kolmogorov_smirnov, quantile_kolmogorov_smirnov, quantile_kolmogorov_smirnov_complement, skewness_kolmogorov_smirnov, support_kolmogorov_smirnov, variance_kolmogorov_smirnov
    r = []
    s = []
    s.append(attempt((lambda: mean_kolmogorov_smirnov(d))))
    s.append(attempt((lambda: median_kolmogorov_smirnov(d))))
    s.append(attempt((lambda: mode_kolmogorov_smirnov(d))))
    s.append(attempt((lambda: standard_deviation_kolmogorov_smirnov(d))))
    s.append(attempt((lambda: variance_kolmogorov_smirnov(d))))
    s.append(attempt((lambda: skewness_kolmogorov_smirnov(d))))
    s.append(attempt((lambda: kurt_kolmogorov_smirnov(d, 0))))
    s.append(attempt((lambda: kurt_excess_kolmogorov_smirnov(d, 0))))
    s.append(attempt((lambda: support_kolmogorov_smirnov(d)[0])))
    s.append(attempt((lambda: support_kolmogorov_smirnov(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_kolmogorov_smirnov(d, 0.001)))
    b = attempt((lambda: quantile_kolmogorov_smirnov_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_kolmogorov_smirnov(d, 0.05)))
        e = attempt((lambda: quantile_kolmogorov_smirnov(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_kolmogorov_smirnov(d, x))))
        q.append(attempt((lambda: cdf_kolmogorov_smirnov(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_landau(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_landau
    from .distributions.landau import cdf_landau, mean_landau, median_landau, mode_landau, pdf_landau, quantile_landau, quantile_landau_complement, skewness_landau, support_landau, variance_landau
    r = []
    s = []
    s.append(attempt((lambda: mean_landau(d))))
    s.append(attempt((lambda: median_landau(d))))
    s.append(attempt((lambda: mode_landau(d))))
    s.append(attempt((lambda: standard_deviation_landau(d))))
    s.append(attempt((lambda: variance_landau(d))))
    s.append(attempt((lambda: skewness_landau(d))))
    s.append(attempt((lambda: kurt_landau(d, 0))))
    s.append(attempt((lambda: kurt_excess_landau(d, 0))))
    s.append(attempt((lambda: support_landau(d)[0])))
    s.append(attempt((lambda: support_landau(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_landau(d, 0.001)))
    b = attempt((lambda: quantile_landau_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_landau(d, 0.05)))
        e = attempt((lambda: quantile_landau(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_landau(d, x))))
        q.append(attempt((lambda: cdf_landau(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_laplace(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import variance_laplace
    from .distributions.laplace import cdf_laplace, mean_laplace, median_laplace, mode_laplace, pdf_laplace, quantile_laplace, quantile_laplace_complement, skewness_laplace, standard_deviation_laplace, support_laplace
    r = []
    s = []
    s.append(attempt((lambda: mean_laplace(d))))
    s.append(attempt((lambda: median_laplace(d))))
    s.append(attempt((lambda: mode_laplace(d))))
    s.append(attempt((lambda: standard_deviation_laplace(d))))
    s.append(attempt((lambda: variance_laplace(d))))
    s.append(attempt((lambda: skewness_laplace(d))))
    s.append(attempt((lambda: kurt_laplace(d, 0))))
    s.append(attempt((lambda: kurt_excess_laplace(d, 0))))
    s.append(attempt((lambda: support_laplace(d)[0])))
    s.append(attempt((lambda: support_laplace(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_laplace(d, 0.001)))
    b = attempt((lambda: quantile_laplace_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_laplace(d, 0.05)))
        e = attempt((lambda: quantile_laplace(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_laplace(d, x))))
        q.append(attempt((lambda: cdf_laplace(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_logistic(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_logistic
    from .distributions.logistic import cdf_logistic, mean_logistic, median_logistic, mode_logistic, pdf_logistic, quantile_logistic, quantile_logistic_complement, skewness_logistic, support_logistic, variance_logistic
    r = []
    s = []
    s.append(attempt((lambda: mean_logistic(d))))
    s.append(attempt((lambda: median_logistic(d))))
    s.append(attempt((lambda: mode_logistic(d))))
    s.append(attempt((lambda: standard_deviation_logistic(d))))
    s.append(attempt((lambda: variance_logistic(d))))
    s.append(attempt((lambda: skewness_logistic(d))))
    s.append(attempt((lambda: kurt_logistic(d, 0))))
    s.append(attempt((lambda: kurt_excess_logistic(d, 0))))
    s.append(attempt((lambda: support_logistic(d)[0])))
    s.append(attempt((lambda: support_logistic(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_logistic(d, 0.001)))
    b = attempt((lambda: quantile_logistic_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_logistic(d, 0.05)))
        e = attempt((lambda: quantile_logistic(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_logistic(d, x))))
        q.append(attempt((lambda: cdf_logistic(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_lognormal(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_lognormal
    from .distributions.lognormal import cdf_lognormal, mean_lognormal, median_lognormal, mode_lognormal, pdf_lognormal, quantile_lognormal, quantile_lognormal_complement, skewness_lognormal, support_lognormal, variance_lognormal
    r = []
    s = []
    s.append(attempt((lambda: mean_lognormal(d))))
    s.append(attempt((lambda: median_lognormal(d))))
    s.append(attempt((lambda: mode_lognormal(d))))
    s.append(attempt((lambda: standard_deviation_lognormal(d))))
    s.append(attempt((lambda: variance_lognormal(d))))
    s.append(attempt((lambda: skewness_lognormal(d))))
    s.append(attempt((lambda: kurt_lognormal(d, 0))))
    s.append(attempt((lambda: kurt_excess_lognormal(d, 0))))
    s.append(attempt((lambda: support_lognormal(d)[0])))
    s.append(attempt((lambda: support_lognormal(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_lognormal(d, 0.001)))
    b = attempt((lambda: quantile_lognormal_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_lognormal(d, 0.05)))
        e = attempt((lambda: quantile_lognormal(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_lognormal(d, x))))
        q.append(attempt((lambda: cdf_lognormal(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_mapairy(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_mapairy
    from .distributions.mapairy import cdf_mapairy, mean_mapairy, median_mapairy, mode_mapairy, pdf_mapairy, quantile_mapairy, quantile_mapairy_complement, skewness_mapairy, support_mapairy, variance_mapairy
    r = []
    s = []
    s.append(attempt((lambda: mean_mapairy(d))))
    s.append(attempt((lambda: median_mapairy(d))))
    s.append(attempt((lambda: mode_mapairy(d))))
    s.append(attempt((lambda: standard_deviation_mapairy(d))))
    s.append(attempt((lambda: variance_mapairy(d))))
    s.append(attempt((lambda: skewness_mapairy(d))))
    s.append(attempt((lambda: kurt_mapairy(d, 0))))
    s.append(attempt((lambda: kurt_excess_mapairy(d, 0))))
    s.append(attempt((lambda: support_mapairy(d)[0])))
    s.append(attempt((lambda: support_mapairy(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_mapairy(d, 0.001)))
    b = attempt((lambda: quantile_mapairy_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_mapairy(d, 0.05)))
        e = attempt((lambda: quantile_mapairy(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_mapairy(d, x))))
        q.append(attempt((lambda: cdf_mapairy(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_negative_binomial(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_negative_binomial, standard_deviation_negative_binomial
    from .distributions.negative_binomial import cdf_negative_binomial, mean_negative_binomial, mode_negative_binomial, pdf_negative_binomial, quantile_negative_binomial, quantile_negative_binomial_complement, skewness_negative_binomial, support_negative_binomial, variance_negative_binomial
    r = []
    s = []
    s.append(attempt((lambda: mean_negative_binomial(d))))
    s.append(attempt((lambda: median_negative_binomial(d))))
    s.append(attempt((lambda: mode_negative_binomial(d))))
    s.append(attempt((lambda: standard_deviation_negative_binomial(d))))
    s.append(attempt((lambda: variance_negative_binomial(d))))
    s.append(attempt((lambda: skewness_negative_binomial(d))))
    s.append(attempt((lambda: kurt_negative_binomial(d, 0))))
    s.append(attempt((lambda: kurt_excess_negative_binomial(d, 0))))
    s.append(attempt((lambda: support_negative_binomial(d)[0])))
    s.append(attempt((lambda: support_negative_binomial(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_negative_binomial(d, 0.001)))
    b = attempt((lambda: quantile_negative_binomial_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_negative_binomial(d, 0.05)))
        e = attempt((lambda: quantile_negative_binomial(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_negative_binomial(d, x))))
        q.append(attempt((lambda: cdf_negative_binomial(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_non_central_beta(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_non_central_beta, standard_deviation_non_central_beta
    from .distributions.non_central_beta import cdf_non_central_beta, mean_non_central_beta, mode_non_central_beta, pdf_non_central_beta, quantile_non_central_beta, quantile_non_central_beta_complement, skewness_non_central_beta, support_non_central_beta, variance_non_central_beta
    r = []
    s = []
    s.append(attempt((lambda: mean_non_central_beta(d))))
    s.append(attempt((lambda: median_non_central_beta(d))))
    s.append(attempt((lambda: mode_non_central_beta(d))))
    s.append(attempt((lambda: standard_deviation_non_central_beta(d))))
    s.append(attempt((lambda: variance_non_central_beta(d))))
    s.append(attempt((lambda: skewness_non_central_beta(d))))
    s.append(attempt((lambda: kurt_non_central_beta(d, 0))))
    s.append(attempt((lambda: kurt_excess_non_central_beta(d, 0))))
    s.append(attempt((lambda: support_non_central_beta(d)[0])))
    s.append(attempt((lambda: support_non_central_beta(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_non_central_beta(d, 0.001)))
    b = attempt((lambda: quantile_non_central_beta_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_non_central_beta(d, 0.05)))
        e = attempt((lambda: quantile_non_central_beta(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_non_central_beta(d, x))))
        q.append(attempt((lambda: cdf_non_central_beta(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_non_central_chi_squared(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_non_central_chi_squared, standard_deviation_non_central_chi_squared
    from .distributions.non_central_chi_squared import cdf_non_central_chi_squared, mean_non_central_chi_squared, mode_non_central_chi_squared, pdf_non_central_chi_squared, quantile_non_central_chi_squared, quantile_non_central_chi_squared_complement, skewness_non_central_chi_squared, support_non_central_chi_squared, variance_non_central_chi_squared
    r = []
    s = []
    s.append(attempt((lambda: mean_non_central_chi_squared(d))))
    s.append(attempt((lambda: median_non_central_chi_squared(d))))
    s.append(attempt((lambda: mode_non_central_chi_squared(d))))
    s.append(attempt((lambda: standard_deviation_non_central_chi_squared(d))))
    s.append(attempt((lambda: variance_non_central_chi_squared(d))))
    s.append(attempt((lambda: skewness_non_central_chi_squared(d))))
    s.append(attempt((lambda: kurt_non_central_chi_squared(d, 0))))
    s.append(attempt((lambda: kurt_excess_non_central_chi_squared(d, 0))))
    s.append(attempt((lambda: support_non_central_chi_squared(d)[0])))
    s.append(attempt((lambda: support_non_central_chi_squared(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_non_central_chi_squared(d, 0.001)))
    b = attempt((lambda: quantile_non_central_chi_squared_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_non_central_chi_squared(d, 0.05)))
        e = attempt((lambda: quantile_non_central_chi_squared(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_non_central_chi_squared(d, x))))
        q.append(attempt((lambda: cdf_non_central_chi_squared(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_non_central_f(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_non_central_f, standard_deviation_non_central_f
    from .distributions.non_central_f import cdf_non_central_f, mean_non_central_f, mode_non_central_f, pdf_non_central_f, quantile_non_central_f, quantile_non_central_f_complement, skewness_non_central_f, support_non_central_f, variance_non_central_f
    r = []
    s = []
    s.append(attempt((lambda: mean_non_central_f(d))))
    s.append(attempt((lambda: median_non_central_f(d))))
    s.append(attempt((lambda: mode_non_central_f(d))))
    s.append(attempt((lambda: standard_deviation_non_central_f(d))))
    s.append(attempt((lambda: variance_non_central_f(d))))
    s.append(attempt((lambda: skewness_non_central_f(d))))
    s.append(attempt((lambda: kurt_non_central_f(d, 0))))
    s.append(attempt((lambda: kurt_excess_non_central_f(d, 0))))
    s.append(attempt((lambda: support_non_central_f(d)[0])))
    s.append(attempt((lambda: support_non_central_f(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_non_central_f(d, 0.001)))
    b = attempt((lambda: quantile_non_central_f_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_non_central_f(d, 0.05)))
        e = attempt((lambda: quantile_non_central_f(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_non_central_f(d, x))))
        q.append(attempt((lambda: cdf_non_central_f(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_non_central_t(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_non_central_t, standard_deviation_non_central_t
    from .distributions.non_central_t import cdf_non_central_t, mean_non_central_t, mode_non_central_t, pdf_non_central_t, quantile_non_central_t, quantile_non_central_t_complement, skewness_non_central_t, support_non_central_t, variance_non_central_t
    r = []
    s = []
    s.append(attempt((lambda: mean_non_central_t(d))))
    s.append(attempt((lambda: median_non_central_t(d))))
    s.append(attempt((lambda: mode_non_central_t(d))))
    s.append(attempt((lambda: standard_deviation_non_central_t(d))))
    s.append(attempt((lambda: variance_non_central_t(d))))
    s.append(attempt((lambda: skewness_non_central_t(d))))
    s.append(attempt((lambda: kurt_non_central_t(d, 0))))
    s.append(attempt((lambda: kurt_excess_non_central_t(d, 0))))
    s.append(attempt((lambda: support_non_central_t(d)[0])))
    s.append(attempt((lambda: support_non_central_t(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_non_central_t(d, 0.001)))
    b = attempt((lambda: quantile_non_central_t_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_non_central_t(d, 0.05)))
        e = attempt((lambda: quantile_non_central_t(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_non_central_t(d, x))))
        q.append(attempt((lambda: cdf_non_central_t(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_normal(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import variance_normal
    from .distributions.normal import cdf_normal, mean_normal, median_normal, mode_normal, pdf_normal, quantile_normal, quantile_normal_complement, skewness_normal, standard_deviation_normal, support_normal
    r = []
    s = []
    s.append(attempt((lambda: mean_normal(d))))
    s.append(attempt((lambda: median_normal(d))))
    s.append(attempt((lambda: mode_normal(d))))
    s.append(attempt((lambda: standard_deviation_normal(d))))
    s.append(attempt((lambda: variance_normal(d))))
    s.append(attempt((lambda: skewness_normal(d))))
    s.append(attempt((lambda: kurt_normal(d, 0))))
    s.append(attempt((lambda: kurt_excess_normal(d, 0))))
    s.append(attempt((lambda: support_normal(d)[0])))
    s.append(attempt((lambda: support_normal(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_normal(d, 0.001)))
    b = attempt((lambda: quantile_normal_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_normal(d, 0.05)))
        e = attempt((lambda: quantile_normal(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_normal(d, x))))
        q.append(attempt((lambda: cdf_normal(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_pareto(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_pareto
    from .distributions.pareto import cdf_pareto, mean_pareto, median_pareto, mode_pareto, pdf_pareto, quantile_pareto, quantile_pareto_complement, skewness_pareto, support_pareto, variance_pareto
    r = []
    s = []
    s.append(attempt((lambda: mean_pareto(d))))
    s.append(attempt((lambda: median_pareto(d))))
    s.append(attempt((lambda: mode_pareto(d))))
    s.append(attempt((lambda: standard_deviation_pareto(d))))
    s.append(attempt((lambda: variance_pareto(d))))
    s.append(attempt((lambda: skewness_pareto(d))))
    s.append(attempt((lambda: kurt_pareto(d, 0))))
    s.append(attempt((lambda: kurt_excess_pareto(d, 0))))
    s.append(attempt((lambda: support_pareto(d)[0])))
    s.append(attempt((lambda: support_pareto(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_pareto(d, 0.001)))
    b = attempt((lambda: quantile_pareto_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_pareto(d, 0.05)))
        e = attempt((lambda: quantile_pareto(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_pareto(d, x))))
        q.append(attempt((lambda: cdf_pareto(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_poisson(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_poisson, standard_deviation_poisson
    from .distributions.poisson import cdf_poisson, mean_poisson, mode_poisson, pdf_poisson, quantile_poisson, quantile_poisson_complement, skewness_poisson, support_poisson, variance_poisson
    r = []
    s = []
    s.append(attempt((lambda: mean_poisson(d))))
    s.append(attempt((lambda: median_poisson(d))))
    s.append(attempt((lambda: mode_poisson(d))))
    s.append(attempt((lambda: standard_deviation_poisson(d))))
    s.append(attempt((lambda: variance_poisson(d))))
    s.append(attempt((lambda: skewness_poisson(d))))
    s.append(attempt((lambda: kurt_poisson(d, 0))))
    s.append(attempt((lambda: kurt_excess_poisson(d, 0))))
    s.append(attempt((lambda: support_poisson(d)[0])))
    s.append(attempt((lambda: support_poisson(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_poisson(d, 0.001)))
    b = attempt((lambda: quantile_poisson_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_poisson(d, 0.05)))
        e = attempt((lambda: quantile_poisson(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_poisson(d, x))))
        q.append(attempt((lambda: cdf_poisson(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_rayleigh(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_rayleigh
    from .distributions.rayleigh import cdf_rayleigh, mean_rayleigh, median_rayleigh, mode_rayleigh, pdf_rayleigh, quantile_rayleigh, quantile_rayleigh_complement, skewness_rayleigh, support_rayleigh, variance_rayleigh
    r = []
    s = []
    s.append(attempt((lambda: mean_rayleigh(d))))
    s.append(attempt((lambda: median_rayleigh(d))))
    s.append(attempt((lambda: mode_rayleigh(d))))
    s.append(attempt((lambda: standard_deviation_rayleigh(d))))
    s.append(attempt((lambda: variance_rayleigh(d))))
    s.append(attempt((lambda: skewness_rayleigh(d))))
    s.append(attempt((lambda: kurt_rayleigh(d, 0))))
    s.append(attempt((lambda: kurt_excess_rayleigh(d, 0))))
    s.append(attempt((lambda: support_rayleigh(d)[0])))
    s.append(attempt((lambda: support_rayleigh(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_rayleigh(d, 0.001)))
    b = attempt((lambda: quantile_rayleigh_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_rayleigh(d, 0.05)))
        e = attempt((lambda: quantile_rayleigh(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_rayleigh(d, x))))
        q.append(attempt((lambda: cdf_rayleigh(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_saspoint5(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_saspoint5
    from .distributions.saspoint5 import cdf_saspoint5, mean_saspoint5, median_saspoint5, mode_saspoint5, pdf_saspoint5, quantile_saspoint5, quantile_saspoint5_complement, skewness_saspoint5, support_saspoint5, variance_saspoint5
    r = []
    s = []
    s.append(attempt((lambda: mean_saspoint5(d))))
    s.append(attempt((lambda: median_saspoint5(d))))
    s.append(attempt((lambda: mode_saspoint5(d))))
    s.append(attempt((lambda: standard_deviation_saspoint5(d))))
    s.append(attempt((lambda: variance_saspoint5(d))))
    s.append(attempt((lambda: skewness_saspoint5(d))))
    s.append(attempt((lambda: kurt_saspoint5(d, 0))))
    s.append(attempt((lambda: kurt_excess_saspoint5(d, 0))))
    s.append(attempt((lambda: support_saspoint5(d)[0])))
    s.append(attempt((lambda: support_saspoint5(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_saspoint5(d, 0.001)))
    b = attempt((lambda: quantile_saspoint5_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_saspoint5(d, 0.05)))
        e = attempt((lambda: quantile_saspoint5(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_saspoint5(d, x))))
        q.append(attempt((lambda: cdf_saspoint5(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_skew_normal(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import median_skew_normal, standard_deviation_skew_normal
    from .distributions.skew_normal import cdf_skew_normal, mean_skew_normal, mode_skew_normal, pdf_skew_normal, quantile_skew_normal, quantile_skew_normal_complement, skewness_skew_normal, support_skew_normal, variance_skew_normal
    r = []
    s = []
    s.append(attempt((lambda: mean_skew_normal(d))))
    s.append(attempt((lambda: median_skew_normal(d))))
    s.append(attempt((lambda: mode_skew_normal(d))))
    s.append(attempt((lambda: standard_deviation_skew_normal(d))))
    s.append(attempt((lambda: variance_skew_normal(d))))
    s.append(attempt((lambda: skewness_skew_normal(d))))
    s.append(attempt((lambda: kurt_skew_normal(d, 0))))
    s.append(attempt((lambda: kurt_excess_skew_normal(d, 0))))
    s.append(attempt((lambda: support_skew_normal(d)[0])))
    s.append(attempt((lambda: support_skew_normal(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_skew_normal(d, 0.001)))
    b = attempt((lambda: quantile_skew_normal_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_skew_normal(d, 0.05)))
        e = attempt((lambda: quantile_skew_normal(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_skew_normal(d, x))))
        q.append(attempt((lambda: cdf_skew_normal(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_students_t(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_students_t
    from .distributions.students_t import cdf_students_t, mean_students_t, median_students_t, mode_students_t, pdf_students_t, quantile_students_t, quantile_students_t_complement, skewness_students_t, support_students_t, variance_students_t
    r = []
    s = []
    s.append(attempt((lambda: mean_students_t(d))))
    s.append(attempt((lambda: median_students_t(d))))
    s.append(attempt((lambda: mode_students_t(d))))
    s.append(attempt((lambda: standard_deviation_students_t(d))))
    s.append(attempt((lambda: variance_students_t(d))))
    s.append(attempt((lambda: skewness_students_t(d))))
    s.append(attempt((lambda: kurt_students_t(d, 0))))
    s.append(attempt((lambda: kurt_excess_students_t(d, 0))))
    s.append(attempt((lambda: support_students_t(d)[0])))
    s.append(attempt((lambda: support_students_t(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_students_t(d, 0.001)))
    b = attempt((lambda: quantile_students_t_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_students_t(d, 0.05)))
        e = attempt((lambda: quantile_students_t(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_students_t(d, x))))
        q.append(attempt((lambda: cdf_students_t(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_triangular(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_triangular
    from .distributions.triangular import cdf_triangular, mean_triangular, median_triangular, mode_triangular, pdf_triangular, quantile_triangular, quantile_triangular_complement, skewness_triangular, support_triangular, variance_triangular
    r = []
    s = []
    s.append(attempt((lambda: mean_triangular(d))))
    s.append(attempt((lambda: median_triangular(d))))
    s.append(attempt((lambda: mode_triangular(d))))
    s.append(attempt((lambda: standard_deviation_triangular(d))))
    s.append(attempt((lambda: variance_triangular(d))))
    s.append(attempt((lambda: skewness_triangular(d))))
    s.append(attempt((lambda: kurt_triangular(d, 0))))
    s.append(attempt((lambda: kurt_excess_triangular(d, 0))))
    s.append(attempt((lambda: support_triangular(d)[0])))
    s.append(attempt((lambda: support_triangular(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_triangular(d, 0.001)))
    b = attempt((lambda: quantile_triangular_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_triangular(d, 0.05)))
        e = attempt((lambda: quantile_triangular(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_triangular(d, x))))
        q.append(attempt((lambda: cdf_triangular(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_uniform(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_uniform
    from .distributions.uniform import cdf_uniform, mean_uniform, median_uniform, mode_uniform, pdf_uniform, quantile_uniform, quantile_uniform_complement, skewness_uniform, support_uniform, variance_uniform
    r = []
    s = []
    s.append(attempt((lambda: mean_uniform(d))))
    s.append(attempt((lambda: median_uniform(d))))
    s.append(attempt((lambda: mode_uniform(d))))
    s.append(attempt((lambda: standard_deviation_uniform(d))))
    s.append(attempt((lambda: variance_uniform(d))))
    s.append(attempt((lambda: skewness_uniform(d))))
    s.append(attempt((lambda: kurt_uniform(d, 0))))
    s.append(attempt((lambda: kurt_excess_uniform(d, 0))))
    s.append(attempt((lambda: support_uniform(d)[0])))
    s.append(attempt((lambda: support_uniform(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_uniform(d, 0.001)))
    b = attempt((lambda: quantile_uniform_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_uniform(d, 0.05)))
        e = attempt((lambda: quantile_uniform(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_uniform(d, x))))
        q.append(attempt((lambda: cdf_uniform(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_von_mises(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.von_mises import cdf_von_mises, mean_von_mises, median_von_mises, mode_von_mises, pdf_von_mises, quantile_von_mises, quantile_von_mises_complement, skewness_von_mises, standard_deviation_von_mises, support_von_mises, variance_von_mises
    r = []
    s = []
    s.append(attempt((lambda: mean_von_mises(d))))
    s.append(attempt((lambda: median_von_mises(d))))
    s.append(attempt((lambda: mode_von_mises(d))))
    s.append(attempt((lambda: standard_deviation_von_mises(d))))
    s.append(attempt((lambda: variance_von_mises(d))))
    s.append(attempt((lambda: skewness_von_mises(d))))
    s.append(attempt((lambda: kurt_von_mises(d, 0))))
    s.append(attempt((lambda: kurt_excess_von_mises(d, 0))))
    s.append(attempt((lambda: support_von_mises(d)[0])))
    s.append(attempt((lambda: support_von_mises(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_von_mises(d, 0.001)))
    b = attempt((lambda: quantile_von_mises_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_von_mises(d, 0.05)))
        e = attempt((lambda: quantile_von_mises(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_von_mises(d, x))))
        q.append(attempt((lambda: cdf_von_mises(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def describe_weibull(d, points, discrete):
    from .distributions.complement import complement
    from .distributions.detail.derived_accessors import standard_deviation_weibull
    from .distributions.weibull import cdf_weibull, mean_weibull, median_weibull, mode_weibull, pdf_weibull, quantile_weibull, quantile_weibull_complement, skewness_weibull, support_weibull, variance_weibull
    r = []
    s = []
    s.append(attempt((lambda: mean_weibull(d))))
    s.append(attempt((lambda: median_weibull(d))))
    s.append(attempt((lambda: mode_weibull(d))))
    s.append(attempt((lambda: standard_deviation_weibull(d))))
    s.append(attempt((lambda: variance_weibull(d))))
    s.append(attempt((lambda: skewness_weibull(d))))
    s.append(attempt((lambda: kurt_weibull(d, 0))))
    s.append(attempt((lambda: kurt_excess_weibull(d, 0))))
    s.append(attempt((lambda: support_weibull(d)[0])))
    s.append(attempt((lambda: support_weibull(d)[1])))
    r.append(_cp(s))
    a = attempt((lambda: quantile_weibull(d, 0.001)))
    b = attempt((lambda: quantile_weibull_complement(complement(d, 0.001))))
    if not (b > a):
        c = attempt((lambda: quantile_weibull(d, 0.05)))
        e = attempt((lambda: quantile_weibull(d, 0.95)))
        a = c
        b = e
    if discrete:
        a = _floor(a)
        b = _ceil(b)
        points = _i32(min(400.0, b - a))
        if points < 1:
            points = 1
            b = a + 1.0
        b = a + float(points)
    i = 0
    while i <= points:
        x = a + _div((b - a) * float(i), float(points))
        q = []
        q.append(x)
        q.append(attempt((lambda: pdf_weibull(d, x))))
        q.append(attempt((lambda: cdf_weibull(d, x))))
        r.append(_cp(q))
        i += 1
    return r
def boost_tgamma(z):
    from .special_functions.gamma import tgamma_6
    return tgamma_6(z)
def boost_tgamma1pm1(z):
    from .special_functions.gamma import tgamma1pm1_2
    return tgamma1pm1_2(z)
def boost_lgamma(z):
    from .special_functions.gamma import lgamma_6
    return lgamma_6(z)
def boost_lgamma_sign(z):
    return lsign(z)
def boost_digamma(x):
    from .special_functions.digamma import digamma_2
    return digamma_2(x)
def boost_trigamma(x):
    from .special_functions.trigamma import trigamma_2
    return trigamma_2(x)
def given(x):
    return not _isnan(x)
def boost_polygamma(n, x):
    from .special_functions.polygamma import polygamma_2
    return polygamma_2(n, x)
def same(a, b):
    if len(a) != len(b):
        raise _domain_error('The tables must have the same number of values')
def boost_tgamma_ratio(a, b):
    from .special_functions.gamma import tgamma_ratio_2
    return tgamma_ratio_2(a, b)
def midpoint(a, b):
    return a + (b - a)/2.0
def boost_tgamma_delta_ratio(a, delta):
    from .special_functions.gamma import tgamma_delta_ratio_2
    return tgamma_delta_ratio_2(a, delta)
def boost_gamma_p(a, x):
    from .special_functions.gamma import gamma_p_2
    return gamma_p_2(a, x)
def boost_gamma_q(a, x):
    from .special_functions.gamma import gamma_q_2
    return gamma_q_2(a, x)
def boost_tgamma_lower(a, x):
    from .special_functions.gamma import tgamma_lower_2
    return tgamma_lower_2(a, x)
def boost_quad_tanh_sinh(f, a, b, tolerance):
    from .quadrature.tanh_sinh import tanh_sinh
    q = tanh_sinh(15, 8.900295434028806e-308)
    e = [0.0]
    l = [0.0]
    n = [0]
    r = q.integrate(f, a, b, tolerance, (e, 0), (l, 0), (n, 0))
    return [r, e[0], l[0], _s32(n[0])]
def boost_tgamma_upper(a, x):
    from .special_functions.gamma import tgamma_4
    return tgamma_4(a, x)
def boost_lgamma_p(a, x):
    from .special_functions.gamma import lgamma_p_2
    return lgamma_p_2(a, x)
def boost_lgamma_q(a, x):
    from .special_functions.gamma import lgamma_q_2
    return lgamma_q_2(a, x)
def boost_quad_exp_sinh(f, a, b, tolerance):
    from .quadrature.exp_sinh import exp_sinh
    q = exp_sinh(9)
    e = [0.0]
    l = [0.0]
    n = [0]
    r = q.integrate(f, a, b, tolerance, (e, 0), (l, 0), (n, 0))
    return [r, e[0], l[0], _s32(n[0])]
def boost_gamma_p_inv(a, p):
    from .special_functions.detail.igamma_inverse import gamma_p_inv_2
    return gamma_p_inv_2(a, p)
def boost_gamma_q_inv(a, q):
    from .special_functions.detail.igamma_inverse import gamma_q_inv_2
    return gamma_q_inv_2(a, q)
def boost_gamma_p_inva(x, p):
    from .special_functions.detail.gamma_inva import gamma_p_inva_2
    return gamma_p_inva_2(x, p)
def boost_quad_sinh_sinh(f, tolerance):
    from .quadrature.sinh_sinh import sinh_sinh
    q = sinh_sinh(9)
    e = [0.0]
    l = [0.0]
    n = [0]
    r = q.integrate(f, tolerance, (e, 0), (l, 0), (n, 0))
    return [r, e[0], l[0], _s32(n[0])]
def boost_gamma_q_inva(x, q):
    from .special_functions.detail.gamma_inva import gamma_q_inva_2
    return gamma_q_inva_2(x, q)
def boost_gamma_p_derivative(a, x):
    from .special_functions.gamma import gamma_p_derivative_2
    return gamma_p_derivative_2(a, x)
def boost_factorial(n):
    from .special_functions.factorials import factorial_2
    return factorial_2(n)
def boost_double_factorial(n):
    from .special_functions.factorials import double_factorial_2
    return double_factorial_2(n)
def boost_quad_gauss(f, a, b, points):
    from .quadrature.gauss import gauss_integrate_10, gauss_integrate_11, gauss_integrate_12, gauss_integrate_7, gauss_integrate_8, gauss_integrate_9
    l = [0.0]
    r = 0.0
    if points == 0:
        r = gauss_integrate_7(f, a, b, (l, 0))
    elif points == 1:
        r = gauss_integrate_8(f, a, b, (l, 0))
    elif points == 2:
        r = gauss_integrate_9(f, a, b, (l, 0))
    elif points == 3:
        r = gauss_integrate_10(f, a, b, (l, 0))
    elif points == 4:
        r = gauss_integrate_11(f, a, b, (l, 0))
    else:
        r = gauss_integrate_12(f, a, b, (l, 0))
    return [r, l[0]]
def boost_rising_factorial(x, n):
    from .special_functions.factorials import rising_factorial
    return rising_factorial(x, n)
def boost_falling_factorial(x, n):
    from .special_functions.factorials import falling_factorial
    return falling_factorial(x, n)
def boost_binomial_coefficient(n, k):
    from .special_functions.binomial import binomial_coefficient_2
    return binomial_coefficient_2(n, k)
def boost_beta(a, b):
    from .special_functions.beta import beta_5
    return beta_5(a, b)
def boost_beta_lower(a, b, x):
    from .special_functions.beta import beta_3
    return beta_3(a, b, x)
def boost_betac(a, b, x):
    from .special_functions.beta import betac_2
    return betac_2(a, b, x)
def boost_quad_gauss_kronrod(f, a, b, points, max_depth, tolerance):
    from .quadrature.gauss_kronrod import gauss_kronrod_integrate, gauss_kronrod_integrate_2, gauss_kronrod_integrate_3, gauss_kronrod_integrate_4, gauss_kronrod_integrate_5, gauss_kronrod_integrate_6
    e = [0.0]
    l = [0.0]
    r = 0.0
    if points == 0:
        r = gauss_kronrod_integrate(f, a, b, max_depth, tolerance, (e, 0), (l, 0))
    elif points == 1:
        r = gauss_kronrod_integrate_2(f, a, b, max_depth, tolerance, (e, 0), (l, 0))
    elif points == 2:
        r = gauss_kronrod_integrate_3(f, a, b, max_depth, tolerance, (e, 0), (l, 0))
    elif points == 3:
        r = gauss_kronrod_integrate_4(f, a, b, max_depth, tolerance, (e, 0), (l, 0))
    elif points == 4:
        r = gauss_kronrod_integrate_5(f, a, b, max_depth, tolerance, (e, 0), (l, 0))
    else:
        r = gauss_kronrod_integrate_6(f, a, b, max_depth, tolerance, (e, 0), (l, 0))
    return [r, e[0], l[0]]
def boost_ibeta(a, b, x):
    from .special_functions.beta import ibeta_2
    return ibeta_2(a, b, x)
def boost_ibetac(a, b, x):
    from .special_functions.beta import ibetac_2
    return ibetac_2(a, b, x)
def boost_ibeta_inv(a, b, p):
    from .special_functions.detail.ibeta_inverse import ibeta_inv_2
    return ibeta_inv_2(a, b, p)
def boost_ibetac_inv(a, b, q):
    from .special_functions.detail.ibeta_inverse import ibetac_inv_2
    return ibetac_inv_2(a, b, q)
def boost_ibeta_inva(b, x, p):
    from .special_functions.detail.ibeta_inv_ab import ibeta_inva_2
    return ibeta_inva_2(b, x, p)
def boost_ibetac_inva(b, x, q):
    from .special_functions.detail.ibeta_inv_ab import ibetac_inva_2
    return ibetac_inva_2(b, x, q)
def boost_ibeta_invb(a, x, p):
    from .special_functions.detail.ibeta_inv_ab import ibeta_invb_2
    return ibeta_invb_2(a, x, p)
def boost_quad_complex_line(f, z0, z1, max_depth, tolerance):
    from .quadrature.gauss_kronrod import gauss_kronrod_integrate_7
    e = [0.0]
    d = z1 - z0
    g = (lambda t: f(z0 + d * t) * d)
    r = gauss_kronrod_integrate_7(g, 0.0, 1.0, max_depth, tolerance, (e, 0), None)
    return [r, e[0]]
def boost_ibetac_invb(a, x, q):
    from .special_functions.detail.ibeta_inv_ab import ibetac_invb_2
    return ibetac_invb_2(a, x, q)
def boost_ibeta_derivative(a, b, x):
    from .special_functions.beta import ibeta_derivative_2
    return ibeta_derivative_2(a, b, x)
def boost_erf(z):
    from .special_functions.erf import erf_2
    return erf_2(z)
def boost_erfc(z):
    from .special_functions.erf import erfc_2
    return erfc_2(z)
def boost_quad_gauss_hermite(f, points):
    from .quadrature.gauss_hermite import gauss_hermite_integrate, gauss_hermite_integrate_2, gauss_hermite_integrate_3, gauss_hermite_integrate_4, gauss_hermite_integrate_5
    l = [0.0]
    r = 0.0
    if points == 0:
        r = gauss_hermite_integrate(f, (l, 0))
    elif points == 1:
        r = gauss_hermite_integrate_2(f, (l, 0))
    elif points == 2:
        r = gauss_hermite_integrate_3(f, (l, 0))
    elif points == 3:
        r = gauss_hermite_integrate_4(f, (l, 0))
    else:
        r = gauss_hermite_integrate_5(f, (l, 0))
    return [r, l[0]]
def boost_erf_inv(p):
    from .special_functions.detail.erf_inv import erf_inv_2
    return erf_inv_2(p)
def boost_erfc_inv(q):
    from .special_functions.detail.erf_inv import erfc_inv_3
    return erfc_inv_3(q)
def boost_owens_t(h, a):
    from .special_functions.owens_t import owens_t_3
    return owens_t_3(h, a)
def boost_legendre_p(n, x):
    from .special_functions.legendre import legendre_p_2
    return legendre_p_2(n, x)
def boost_legendre_p_prime(n, x):
    from .special_functions.legendre import legendre_p_prime_2
    return legendre_p_prime_2(n, x)
def boost_quad_trapezoidal(f, a, b, tolerance, max_refinements):
    from .quadrature.trapezoidal import trapezoidal_2
    e = [0.0]
    l = [0.0]
    r = trapezoidal_2(f, a, b, tolerance, max_refinements, (e, 0), (l, 0))
    return [r, e[0], l[0]]
def boost_assoc_legendre_p(n, m, x):
    from .special_functions.legendre import legendre_p_4
    return legendre_p_4(n, m, x)
def boost_legendre_q(n, x):
    from .special_functions.legendre import legendre_q_2
    return legendre_q_2(n, x)
def boost_quad_ooura_fourier(f, omega, kind, tolerance):
    from .quadrature.ooura_fourier_integrals import ooura_fourier_cos, ooura_fourier_sin
    r = [0.0, 0.0]
    if kind == 0:
        q = ooura_fourier_sin(tolerance, 8)
        r = q.integrate(f, omega)
    else:
        q2 = ooura_fourier_cos(tolerance, 8)
        r = q2.integrate(f, omega)
    return [r[0], r[1]]
def boost_laguerre(n, x):
    from .special_functions.laguerre import laguerre_3
    return laguerre_3(n, x)
def boost_assoc_laguerre(n, m, x):
    from .special_functions.laguerre import laguerre_5
    return laguerre_5(n, m, x)
def boost_hermite(n, x):
    from .special_functions.hermite import hermite_2
    return hermite_2(n, x)
def boost_chebyshev_t(n, x):
    from .special_functions.chebyshev import chebyshev_t_2
    return chebyshev_t_2(n, x)
def boost_chebyshev_u(n, x):
    from .special_functions.chebyshev import chebyshev_u_2
    return chebyshev_u_2(n, x)
def boost_quad_rectangle(f, a, b, c, d, tolerance):
    from .quadrature.van_den_bos_unit_square import van_den_bos_unit_square
    e = [0.0]
    l = [0.0]
    A = (b - a) * (d - c)
    n = [0]
    g = (lambda x, y: f(a + (b - a) * x, c + (d - c) * y))
    r = van_den_bos_unit_square(g, tolerance, (e, 0), (l, 0), (n, 0))
    return [r * A, e[0] * abs(A), l[0] * abs(A), _s32(n[0])]
def boost_chebyshev_t_prime(n, x):
    from .special_functions.chebyshev import chebyshev_t_prime_2
    return chebyshev_t_prime_2(n, x)
def boost_gegenbauer(n, lambda_, x):
    from .special_functions.gegenbauer import gegenbauer
    return gegenbauer(n, lambda_, x)
def wavelet_transform_p(f, s, t):
    from .quadrature.wavelet_transforms import daubechies_wavelet_transform
    w = daubechies_wavelet_transform(f, 8, 2.220446049250313e-14, 12)
    return w(s, t)
def wavelet_transform_p_2(f, s, t):
    from .quadrature.wavelet_transforms import daubechies_wavelet_transform_2
    w = daubechies_wavelet_transform_2(f, 8, 2.220446049250313e-14, 12)
    return w(s, t)
def wavelet_transform_p_3(f, s, t):
    from .quadrature.wavelet_transforms import daubechies_wavelet_transform_3
    w = daubechies_wavelet_transform_3(f, 8, 2.220446049250313e-14, 12)
    return w(s, t)
def wavelet_transform_p_4(f, s, t):
    from .quadrature.wavelet_transforms import daubechies_wavelet_transform_4
    w = daubechies_wavelet_transform_4(f, 8, 2.220446049250313e-14, 12)
    return w(s, t)
def wavelet_transform_p_5(f, s, t):
    from .quadrature.wavelet_transforms import daubechies_wavelet_transform_5
    w = daubechies_wavelet_transform_5(f, 8, 2.220446049250313e-14, 12)
    return w(s, t)
def wavelet_transform_p_6(f, s, t):
    from .quadrature.wavelet_transforms import daubechies_wavelet_transform_6
    w = daubechies_wavelet_transform_6(f, 8, 2.220446049250313e-14, 12)
    return w(s, t)
def boost_gegenbauer_derivative(n, lambda_, x, k):
    from .special_functions.gegenbauer import gegenbauer_derivative
    return gegenbauer_derivative(n, lambda_, x, k)
def boost_jacobi(n, alpha, beta, x):
    from .special_functions.jacobi import jacobi
    return jacobi(n, alpha, beta, x)
def boost_wavelet_transform(f, scale, position, vanishing_moments):
    if vanishing_moments == 0:
        return wavelet_transform_p(f, scale, position)
    elif vanishing_moments == 1:
        return wavelet_transform_p_2(f, scale, position)
    elif vanishing_moments == 2:
        return wavelet_transform_p_3(f, scale, position)
    elif vanishing_moments == 3:
        return wavelet_transform_p_4(f, scale, position)
    elif vanishing_moments == 4:
        return wavelet_transform_p_5(f, scale, position)
    else:
        return wavelet_transform_p_6(f, scale, position)
def boost_jacobi_derivative(n, alpha, beta, x, k):
    from .special_functions.jacobi import jacobi_derivative
    return jacobi_derivative(n, alpha, beta, x, k)
def boost_spherical_harmonic(n, m, theta, phi):
    from .special_functions.spherical_harmonic import spherical_harmonic_3
    return spherical_harmonic_3(n, m, theta, phi)
def boost_spherical_harmonic_r(n, m, theta, phi):
    from .special_functions.spherical_harmonic import spherical_harmonic_r_3
    return spherical_harmonic_r_3(n, m, theta, phi)
def boost_spherical_harmonic_i(n, m, theta, phi):
    from .special_functions.spherical_harmonic import spherical_harmonic_i_3
    return spherical_harmonic_i_3(n, m, theta, phi)
def boost_root_bracket(f, a, b, method, bits, max_iterations):
    from .tools.roots import bisect_4
    from .tools.toms748_solve import eps_tolerance, toms748_solve_15
    tol = eps_tolerance(bits & 0xffffffff)
    n = [max_iterations]
    r = toms748_solve_15(f, a, b, _cp(tol), (n, 0)) if method == 0 else bisect_4(f, a, b, _cp(tol), (n, 0))
    x = midpoint(r[0], r[1])
    return [x, f(x), r[0], r[1], _s32(n[0])]
def boost_cyl_bessel_j(v, x):
    from .special_functions.bessel import cyl_bessel_j_3
    return cyl_bessel_j_3(v, x)
def boost_cyl_neumann(v, x):
    from .special_functions.bessel import cyl_neumann_3
    return cyl_neumann_3(v, x)
def boost_cyl_bessel_i(v, x):
    from .special_functions.bessel import cyl_bessel_i_3
    return cyl_bessel_i_3(v, x)
def boost_cyl_bessel_k(v, x):
    from .special_functions.bessel import cyl_bessel_k_2
    return cyl_bessel_k_2(v, x)
def boost_cyl_bessel_j_prime(v, x):
    from .special_functions.bessel_prime import cyl_bessel_j_prime_2
    return cyl_bessel_j_prime_2(v, x)
def boost_root_guess(f, guess, factor, rising, bits, max_iterations):
    from .tools.toms748_solve import bracket_and_solve_root_10, eps_tolerance
    tol = eps_tolerance(bits & 0xffffffff)
    n = [max_iterations]
    r = bracket_and_solve_root_10(f, guess, factor, rising == 1, _cp(tol), (n, 0))
    x = midpoint(r[0], r[1])
    return [x, f(x), r[0], r[1], _s32(n[0])]
def boost_cyl_neumann_prime(v, x):
    from .special_functions.bessel_prime import cyl_neumann_prime_2
    return cyl_neumann_prime_2(v, x)
def boost_cyl_bessel_i_prime(v, x):
    from .special_functions.bessel_prime import cyl_bessel_i_prime_2
    return cyl_bessel_i_prime_2(v, x)
def slope(f, x):
    from .differentiation.finite_difference import finite_difference_derivative_6
    e = [0.0]
    return finite_difference_derivative_6(f, x, (e, 0))
def boost_cyl_bessel_k_prime(v, x):
    from .special_functions.bessel_prime import cyl_bessel_k_prime_2
    return cyl_bessel_k_prime_2(v, x)
def boost_sph_bessel(n, x):
    from .special_functions.bessel import sph_bessel_2
    return sph_bessel_2(n, x)
def boost_sph_neumann(n, x):
    from .special_functions.bessel import sph_neumann_2
    return sph_neumann_2(n, x)
def boost_root_derivatives(f, df, d2f, guess, min_, max_, method, bits, max_iterations):
    from .tools.roots import halley_iterate, newton_raphson_iterate, schroder_iterate
    g1 = df
    g2 = d2f
    if not (g1 is not None):
        g1 = (lambda x: slope(f, x))
    if not (g2 is not None):
        g2 = (lambda x: slope(g1, x))
    n = [max_iterations]
    x = 0.0
    h = (lambda t: [f(t), g1(t), g2(t)])
    if method == 0:
        x = newton_raphson_iterate((lambda t: [f(t), g1(t)]), guess, min_, max_, bits, (n, 0))
    elif method == 1:
        x = halley_iterate(h, guess, min_, max_, bits, (n, 0))
    else:
        x = schroder_iterate(h, guess, min_, max_, bits, (n, 0))
    return [x, f(x), _s32(n[0])]
def boost_sph_bessel_prime(n, x):
    from .special_functions.bessel_prime import sph_bessel_prime_2
    return sph_bessel_prime_2(n, x)
def boost_sph_neumann_prime(n, x):
    from .special_functions.bessel_prime import sph_neumann_prime_2
    return sph_neumann_prime_2(n, x)
def boost_cyl_bessel_j_zero(v, m):
    from .special_functions.bessel import cyl_bessel_j_zero_2
    return cyl_bessel_j_zero_2(v, m)
def boost_cyl_neumann_zero(v, m):
    from .special_functions.bessel import cyl_neumann_zero_2
    return cyl_neumann_zero_2(v, m)
def boost_cyl_hankel_1(v, x):
    from .special_functions.hankel import cyl_hankel_1_2
    return cyl_hankel_1_2(v, x)
def boost_cyl_hankel_2(v, x):
    from .special_functions.hankel import cyl_hankel_2_2
    return cyl_hankel_2_2(v, x)
def boost_root_complex_newton(f, df, guess, max_iterations):
    from .tools.roots import complex_newton
    z = complex_newton((lambda t: [f(t), df(t)]), guess, max_iterations)
    return [z, f(z)]
def boost_sph_hankel_1(v, x):
    from .special_functions.hankel import sph_hankel_1_2
    return sph_hankel_1_2(v, x)
def boost_sph_hankel_2(v, x):
    from .special_functions.hankel import sph_hankel_2_2
    return sph_hankel_2_2(v, x)
def boost_quadratic_roots(a, b, c):
    from .tools.roots import quadratic_roots
    r = quadratic_roots(a, b, c)
    return [r[0], r[1]]
def boost_airy_ai(x):
    from .special_functions.airy import airy_ai_2
    return airy_ai_2(x)
def boost_airy_bi(x):
    from .special_functions.airy import airy_bi_2
    return airy_bi_2(x)
def boost_cubic_roots(a, b, c, d):
    from .tools.cubic_roots import cubic_root_condition_number, cubic_roots
    r = cubic_roots(a, b, c, d)
    v = []
    k = []
    for x in r:
        if given(x):
            v.append(x)
            k.append(cubic_root_condition_number(a, b, c, d, x))
    return [_cp(v), _cp(k)]
def boost_airy_ai_prime(x):
    from .special_functions.airy import airy_ai_prime_2
    return airy_ai_prime_2(x)
def boost_airy_bi_prime(x):
    from .special_functions.airy import airy_bi_prime_2
    return airy_bi_prime_2(x)
def boost_quartic_roots(a, b, c, d, e):
    from .tools.quartic_roots import quartic_roots
    r = quartic_roots(a, b, c, d, e)
    v = []
    for x in r:
        if given(x):
            v.append(x)
    return v
def boost_airy_ai_zero(m):
    from .special_functions.airy import airy_ai_zero_2
    return airy_ai_zero_2(m)
def trim(c):
    while not (not c) and c[-1] == 0.0:
        c.pop()
    return c
def boost_airy_bi_zero(m):
    from .special_functions.airy import airy_bi_zero_2
    return airy_bi_zero_2(m)
def boost_ellint_rf(x, y, z):
    from .special_functions.ellint_rf import ellint_rf_2
    return ellint_rf_2(x, y, z)
def boost_ellint_rd(x, y, z):
    from .special_functions.ellint_rd import ellint_rd_2
    return ellint_rd_2(x, y, z)
def boost_polynomial_roots(coefficients):
    from .tools.polynomial_roots import polynomial_roots
    c = trim(_cp(coefficients))
    r = []
    for z in polynomial_roots(c):
        r.append(z)
    e = []
    for z2 in r:
        s = complex(0.0)
        i = len(c)
        while (i, i := (i - 1) & 0xffffffffffffffff)[0] > 0:
            s = s * z2 + c[i]
        e.append(abs(s))
    return [_cp(r), _cp(e)]
def boost_ellint_rj(x, y, z, p):
    from .special_functions.ellint_rj import ellint_rj_2
    return ellint_rj_2(x, y, z, p)
def boost_ellint_rc(x, y):
    from .special_functions.ellint_rc import ellint_rc_2
    return ellint_rc_2(x, y)
def boost_minimum_brent(f, a, b, bits, max_iterations):
    from .tools.minima import brent_find_minima
    n = [max_iterations]
    r = brent_find_minima(f, a, b, bits, (n, 0))
    return [r[0], r[1], _s32(n[0])]
def boost_ellint_rg(x, y, z):
    from .special_functions.ellint_rg import ellint_rg_2
    return ellint_rg_2(x, y, z)
def boost_ellint_1(k, phi):
    from .special_functions.ellint_1 import ellint_1_4
    return ellint_1_4(k, phi)
def boost_comp_ellint_1(k):
    from .special_functions.ellint_1 import ellint_1_6
    return ellint_1_6(k)
def boost_ellint_2(k, phi):
    from .special_functions.ellint_2 import ellint_2_3
    return ellint_2_3(k, phi)
def boost_minimum_global(f, lower, upper, initial_guess, method, population, generations, seed):
    from .optimization.cma_es import cma_es, cma_es_parameters
    from .optimization.differential_evolution import differential_evolution, differential_evolution_parameters
    from .optimization.jso import jso, jso_parameters
    from .optimization.random_search import random_search, random_search_parameters
    same(lower, upper)
    gen = _mersenne_twister_engine(seed)
    calls = 0
    x = []
    guess = _cp(initial_guess)
    def f1(t):
        nonlocal calls
        calls += 1
        return f(t)
    g = f1
    if not (not guess):
        same(guess, lower)
    if method == 0:
        p = differential_evolution_parameters()
        p.lower_bounds = _cp(lower)
        p.upper_bounds = _cp(upper)
        if population != 0:
            p.NP = population
        p.max_generations = generations
        p.threads = 1
        if not (not guess):
            p.initial_guess = ([guess], 0)
        x = differential_evolution(g, p, gen, _nan, None, None, None)
    elif method == 1:
        p2 = jso_parameters()
        p2.lower_bounds = _cp(lower)
        p2.upper_bounds = _cp(upper)
        p2.initial_population_size = population
        p2.max_function_evaluations = (population if population != 0 else 40) * generations
        p2.threads = 1
        if not (not guess):
            p2.initial_guess = ([guess], 0)
        x = jso(g, p2, gen, _nan, None, None, None)
    elif method == 2:
        p3 = cma_es_parameters()
        p3.lower_bounds = _cp(lower)
        p3.upper_bounds = _cp(upper)
        p3.population_size = population
        p3.max_generations = generations
        if not (not guess):
            p3.initial_guess = ([guess], 0)
        x = cma_es(g, p3, gen, _nan, None, None, None)
    else:
        p4 = random_search_parameters()
        p4.lower_bounds = _cp(lower)
        p4.upper_bounds = _cp(upper)
        p4.max_function_calls = (population if population != 0 else 40) * generations
        p4.threads = 1
        if not (not guess):
            p4.initial_guess = ([guess], 0)
        x = random_search(g, p4, gen, _nan, None, None, None)
    return [f(x), _cp(x), calls]
def boost_comp_ellint_2(k):
    from .special_functions.ellint_2 import ellint_2_6
    return ellint_2_6(k)
def boost_ellint_3(k, n, phi):
    from .special_functions.ellint_3 import ellint_3_4
    return ellint_3_4(k, n, phi)
def boost_comp_ellint_3(k, n):
    from .special_functions.ellint_3 import ellint_3_6
    return ellint_3_6(k, n)
def boost_ellint_d(k, phi):
    from .special_functions.ellint_d import ellint_d_4
    return ellint_d_4(k, phi)
def boost_comp_ellint_d(k):
    from .special_functions.ellint_d import ellint_d_3
    return ellint_d_3(k)
def boost_jacobi_zeta(k, phi):
    from .special_functions.jacobi_zeta import jacobi_zeta_2
    return jacobi_zeta_2(k, phi)
def boost_heuman_lambda(k, phi):
    from .special_functions.heuman_lambda import heuman_lambda_2
    return heuman_lambda_2(k, phi)
def boost_jacobi_sn(k, u):
    from .special_functions.jacobi_elliptic import jacobi_sn_2
    return jacobi_sn_2(k, u)
class ObjEval():
    def __init__(self):
        pass
    def __call__(self, f, x):
        return f[0][f[1]](x)
def boost_jacobi_cn(k, u):
    from .special_functions.jacobi_elliptic import jacobi_cn_2
    return jacobi_cn_2(k, u)
class GradEval():
    _shared = ('g',)
    def __init__(self):
        self.g = None
    def init(self):
        self.g = None
        return self
    def __call__(self, f, x, ev, v, r):
        v[0][v[1]] = ev(f, x)
        if self.g is not None:
            _asg(r, self.g(x))
            return
        _resize(r, len(x), lambda: 0.0)
        i = 0
        while i < len(x):
            keep = x[i]
            def f1(t):
                x[i] = t
                return f[0][f[1]](x)
            h = f1
            r[i] = slope(h, keep)
            x[i] = keep
            i += 1
def boost_jacobi_dn(k, u):
    from .special_functions.jacobi_elliptic import jacobi_dn_2
    return jacobi_dn_2(k, u)
def boost_jacobi_cd(k, u):
    from .special_functions.jacobi_elliptic import jacobi_cd_2
    return jacobi_cd_2(k, u)
def boost_jacobi_cs(k, u):
    from .special_functions.jacobi_elliptic import jacobi_cs_2
    return jacobi_cs_2(k, u)
class Start():
    def __init__(self):
        pass
    def __call__(self, _a):
        pass
def boost_jacobi_dc(k, u):
    from .special_functions.jacobi_elliptic import jacobi_dc_2
    return jacobi_dc_2(k, u)
def boost_jacobi_ds(k, u):
    from .special_functions.jacobi_elliptic import jacobi_ds_2
    return jacobi_ds_2(k, u)
def boost_jacobi_nc(k, u):
    from .special_functions.jacobi_elliptic import jacobi_nc_2
    return jacobi_nc_2(k, u)
def boost_minimum_gradient(f, gradient, start, method, learning_rate, momentum, tolerance, max_iterations):
    from .optimization.detail.line_search_policies import strong_wolfe_line_search_policy
    from .optimization.gradient_descent import make_gradient_descent
    from .optimization.lbfgs import make_lbfgs
    from .optimization.minimizer import gradient_norm_convergence_policy, max_iter_termination_policy, minimize, minimize_2, minimize_3, optimization_result, unconstrained_policy
    from .optimization.nesterov import make_nag
    learning_rate = [learning_rate]
    x = _cp(start)
    F = [f]
    ge = GradEval().init()
    ge.g = gradient
    conv = gradient_norm_convergence_policy(tolerance)
    term = max_iter_termination_policy(max_iterations)
    r = optimization_result()
    oe = ObjEval()
    if method == 0:
        o = make_lbfgs(F[0], x, 10, Start(), ObjEval(), _cp(ge), strong_wolfe_line_search_policy().init(1.0, 0.0001, 0.9, 2.0, 20))
        r = minimize(o, unconstrained_policy(), _cp(conv), _cp(term), False)
    elif method == 1:
        o2 = make_nag(F[0], x, learning_rate[0], momentum, Start(), ObjEval(), _cp(ge))
        r = minimize_2(o2, unconstrained_policy(), _cp(conv), _cp(term), False)
    else:
        o3 = make_gradient_descent(F[0], x, (learning_rate, 0), Start(), ObjEval(), _cp(ge))
        r = minimize_3(o3, unconstrained_policy(), _cp(conv), _cp(term), False)
    v = [0.0]
    g = []
    ge((F, 0), x, oe, (v, 0), g)
    return [v[0], _cp(x), _cp(g), _s32(r.num_iter), r.converged]
def boost_jacobi_nd(k, u):
    from .special_functions.jacobi_elliptic import jacobi_nd_2
    return jacobi_nd_2(k, u)
def boost_jacobi_ns(k, u):
    from .special_functions.jacobi_elliptic import jacobi_ns_2
    return jacobi_ns_2(k, u)
def boost_jacobi_sc(k, u):
    from .special_functions.jacobi_elliptic import jacobi_sc_2
    return jacobi_sc_2(k, u)
def boost_jacobi_sd(k, u):
    from .special_functions.jacobi_elliptic import jacobi_sd_2
    return jacobi_sd_2(k, u)
def boost_jacobi_theta1(x, q):
    from .special_functions.jacobi_theta import jacobi_theta1_2
    return jacobi_theta1_2(x, q)
def boost_jacobi_theta2(x, q):
    from .special_functions.jacobi_theta import jacobi_theta2_2
    return jacobi_theta2_2(x, q)
def boost_jacobi_theta3(x, q):
    from .special_functions.jacobi_theta import jacobi_theta3_2
    return jacobi_theta3_2(x, q)
def boost_jacobi_theta4(x, q):
    from .special_functions.jacobi_theta import jacobi_theta4_2
    return jacobi_theta4_2(x, q)
def boost_derivative(f, x, order):
    from .differentiation.finite_difference import finite_difference_derivative_10, finite_difference_derivative_6, finite_difference_derivative_7, finite_difference_derivative_8, finite_difference_derivative_9
    e = [0.0]
    r = 0.0
    if order == 0:
        r = finite_difference_derivative_7(f, x, (e, 0))
    elif order == 1:
        r = finite_difference_derivative_8(f, x, (e, 0))
    elif order == 2:
        r = finite_difference_derivative_9(f, x, (e, 0))
    elif order == 3:
        r = finite_difference_derivative_6(f, x, (e, 0))
    else:
        r = finite_difference_derivative_10(f, x, (e, 0))
    return [r, e[0]]
def boost_jacobi_theta3m1(x, q):
    from .special_functions.jacobi_theta import jacobi_theta3m1_2
    return jacobi_theta3m1_2(x, q)
def boost_jacobi_theta4m1(x, q):
    from .special_functions.jacobi_theta import jacobi_theta4m1_2
    return jacobi_theta4m1_2(x, q)
def boost_jacobi_theta1tau(x, tau):
    from .special_functions.jacobi_theta import jacobi_theta1tau_2
    return jacobi_theta1tau_2(x, tau)
def boost_jacobi_theta2tau(x, tau):
    from .special_functions.jacobi_theta import jacobi_theta2tau_2
    return jacobi_theta2tau_2(x, tau)
def boost_derivative_complex_step(f, x):
    from .differentiation.finite_difference import complex_step_derivative
    return complex_step_derivative(f, x)
def boost_jacobi_theta3tau(x, tau):
    from .special_functions.jacobi_theta import jacobi_theta3tau_2
    return jacobi_theta3tau_2(x, tau)
def boost_jacobi_theta4tau(x, tau):
    from .special_functions.jacobi_theta import jacobi_theta4tau_2
    return jacobi_theta4tau_2(x, tau)
def boost_jacobi_theta3m1tau(x, tau):
    from .special_functions.jacobi_theta import jacobi_theta3m1tau_2
    return jacobi_theta3m1tau_2(x, tau)
def boost_derivative_smoothing(values, spacing, points, degree, derivative):
    from .differentiation.lanczos_smoothing import discrete_lanczos_derivative, discrete_lanczos_derivative_2
    if len(values) < 2 * points + 1:
        raise _domain_error('At least 2 points + 1 values are needed')
    if derivative == 0:
        d = discrete_lanczos_derivative(spacing, points, degree)
        return d.call_2(values)
    d2 = discrete_lanczos_derivative_2(spacing, points, degree)
    return d2.call_2(values)
def boost_jacobi_theta4m1tau(x, tau):
    from .special_functions.jacobi_theta import jacobi_theta4m1tau_2
    return jacobi_theta4m1tau_2(x, tau)
def boost_zeta(s):
    from .special_functions.zeta import zeta_2
    return zeta_2(s)
def boost_expint(x):
    from .special_functions.expint import expint_4
    return expint_4(x)
def boost_expint_n(n, x):
    from .special_functions.expint import expint_2
    return expint_2(n, x)
def boost_hypergeometric_1f0(a, z):
    from .special_functions.hypergeometric_1F0 import hypergeometric_1F0_2
    return hypergeometric_1F0_2(a, z)
def boost_hypergeometric_0f1(b, z):
    from .special_functions.hypergeometric_0F1 import hypergeometric_0F1_2
    return hypergeometric_0F1_2(b, z)
def boost_hamiltonian(dHdp, dHdq, p0, q0, time_step, steps, method):
    from .quadrature.symplectic import integrate_hamiltonian_2
    same(p0, q0)
    r = integrate_hamiltonian_2(_cp(p0), _cp(q0), time_step, steps, dHdp, dHdq, method)
    t = []
    i = 0
    while i < len(r[0]):
        w = []
        w.append(float(i) * time_step)
        for x in r[0][i]:
            w.append(x)
        for x2 in r[1][i]:
            w.append(x2)
        t.append(_cp(w))
        i += 1
    return t
def boost_hypergeometric_2f0(a1, a2, z):
    from .special_functions.hypergeometric_2F0 import hypergeometric_2F0_2
    return hypergeometric_2F0_2(a1, a2, z)
def boost_hypergeometric_1f1(a, b, z):
    from .special_functions.hypergeometric_1F1 import hypergeometric_1F1_2
    return hypergeometric_1F1_2(a, b, z)
def boost_hypergeometric_1f1_regularized(a, b, z):
    from .special_functions.hypergeometric_1F1 import hypergeometric_1F1_regularized_2
    return hypergeometric_1F1_regularized_2(a, b, z)
def boost_log_hypergeometric_1f1(a, b, z):
    from .special_functions.hypergeometric_1F1 import log_hypergeometric_1F1_2
    return log_hypergeometric_1F1_2(a, b, z)
def sample(value, deriv, at, a, b, n):
    p = []
    c = []
    for x in at:
        r = []
        r.append(x)
        r.append(value(x))
        r.append(deriv(x))
        p.append(_cp(r))
    i = 0
    while n > 0 and i <= n:
        x2 = b if i == n else a + _div((b - a) * float(i), float(n))
        r2 = []
        r2.append(x2)
        r2.append(value(x2))
        r2.append(deriv(x2))
        c.append(_cp(r2))
        i += 1
    return [_cp(p), _cp(c)]
def boost_lambert_w0(z):
    from .special_functions.lambert_w import lambert_w0_2
    return lambert_w0_2(z)
def boost_lambert_wm1(z):
    from .special_functions.lambert_w import lambert_wm1_2
    return lambert_wm1_2(z)
def boost_lambert_w0_prime(z):
    from .special_functions.lambert_w import lambert_w0_prime_3
    return lambert_w0_prime_3(z)
def boost_lambert_wm1_prime(z):
    from .special_functions.lambert_w import lambert_wm1_prime_2
    return lambert_wm1_prime_2(z)
def boost_sin_pi(x):
    from .special_functions.sin_pi import sin_pi_2
    return sin_pi_2(x)
def boost_interpolate(x, y, at, method, order, left_slope, right_slope, curve_points):
    from .interpolators.barycentric_rational import barycentric_rational
    from .interpolators.makima import makima
    from .interpolators.pchip import pchip
    same(x, y)
    a = x[0]
    b = x[-1]
    u = _cp(x)
    v = _cp(y)
    if method == 0:
        s = makima(u, v, left_slope, right_slope)
        return sample((lambda t: s(t)), (lambda t: s.prime(t)), at, a, b, curve_points)
    if method == 1:
        s2 = pchip(u, v, left_slope, right_slope)
        return sample((lambda t: s2(t)), (lambda t: s2.prime(t)), at, a, b, curve_points)
    s3 = barycentric_rational((x, 0), (y, 0), len(x), order)
    return sample((lambda t: s3(t)), (lambda t: s3.prime(t)), at, a, b, curve_points)
def boost_cos_pi(x):
    from .special_functions.cos_pi import cos_pi_2
    return cos_pi_2(x)
def boost_log1p(x):
    from .special_functions.log1p import log1p_2
    return log1p_2(x)
def boost_log1pmx(x):
    from .special_functions.log1p import log1pmx_2
    return log1pmx_2(x)
def boost_expm1(x):
    from .special_functions.expm1 import expm1_2
    return expm1_2(x)
def boost_cbrt(x):
    from .special_functions.cbrt import cbrt_2
    return cbrt_2(x)
def boost_rsqrt(x):
    from .special_functions.rsqrt import rsqrt
    return rsqrt(x)
def boost_sqrt1pm1(x):
    from .special_functions.sqrt1pm1 import sqrt1pm1_2
    return sqrt1pm1_2(x)
def boost_interpolate_uniform(y, start, step, at, method, left_slope, right_slope, curve_points):
    from .interpolators.cardinal_cubic_b_spline import cardinal_cubic_b_spline
    from .interpolators.cardinal_quadratic_b_spline import cardinal_quadratic_b_spline
    from .interpolators.cardinal_quintic_b_spline import cardinal_quintic_b_spline
    from .interpolators.cardinal_trigonometric import cardinal_trigonometric
    from .interpolators.whittaker_shannon import whittaker_shannon
    if len(y) < 2:
        raise _domain_error('At least two values are needed')
    a = start
    b = start + step * float((len(y) - 1) & 0xffffffffffffffff)
    v = _cp(y)
    if method == 0:
        s = cardinal_cubic_b_spline((y, 0), len(y), start, step, left_slope, right_slope)
        return sample((lambda t: s(t)), (lambda t: s.prime(t)), at, a, b, curve_points)
    if method == 1:
        s2 = cardinal_quadratic_b_spline(y, start, step, left_slope, right_slope)
        return sample((lambda t: s2(t)), (lambda t: s2.prime(t)), at, a, b, curve_points)
    if method == 2:
        s3 = cardinal_quintic_b_spline(y, start, step, [_nan, _nan], [_nan, _nan])
        return sample((lambda t: s3(t)), (lambda t: s3.prime(t)), at, a, b, curve_points)
    if method == 3:
        s4 = cardinal_trigonometric(y, start, step)
        return sample((lambda t: s4(t)), (lambda t: s4.prime(t)), at, a, b, curve_points)
    s5 = whittaker_shannon(v, start, step)
    return sample((lambda t: s5(t)), (lambda t: s5.prime(t)), at, a, b, curve_points)
def boost_powm1(x, y):
    from .special_functions.powm1 import powm1
    return powm1(x, y)
def boost_pow1p(x, y):
    from .special_functions.pow1p import pow1p
    return pow1p(x, y)
def boost_hypot(x, y):
    from .special_functions.hypot import hypot
    return hypot(x, y)
def boost_sinc_pi(x):
    from .special_functions.sinc import sinc_pi
    return sinc_pi(x)
def boost_sinhc_pi(x):
    from .special_functions.sinhc import sinhc_pi_2
    return sinhc_pi_2(x)
def boost_acosh(x):
    from .special_functions.acosh import acosh_3
    return acosh_3(x)
def boost_asinh(x):
    from .special_functions.asinh import asinh_2
    return asinh_2(x)
def boost_atanh(x):
    from .special_functions.atanh import atanh_3
    return atanh_3(x)
def boost_logaddexp(x1, x2):
    from .special_functions.logaddexp import logaddexp
    return logaddexp(x1, x2)
def boost_interpolate_hermite(x, y, dy, d2y, d3y, at, curve_points):
    from .interpolators.cubic_hermite import cubic_hermite
    from .interpolators.quintic_hermite import quintic_hermite
    from .interpolators.septic_hermite import septic_hermite
    same(x, y)
    same(x, dy)
    a = x[0]
    b = x[-1]
    p = _cp(x)
    q = _cp(y)
    r = _cp(dy)
    s2 = _cp(d2y)
    s3 = _cp(d3y)
    if not d2y:
        s = cubic_hermite(p, q, r)
        return sample((lambda t: s(t)), (lambda t: s.prime(t)), at, a, b, curve_points)
    same(x, d2y)
    if not d3y:
        s4 = quintic_hermite(p, q, r, s2)
        return sample((lambda t: s4(t)), (lambda t: s4.prime(t)), at, a, b, curve_points)
    same(x, d3y)
    s5 = septic_hermite(p, q, r, s2, s3)
    return sample((lambda t: s5(t)), (lambda t: s5.prime(t)), at, a, b, curve_points)
def boost_logit(p):
    from .special_functions.logit import logit_2
    return logit_2(p)
def boost_logistic_sigmoid(x):
    from .special_functions.logistic_sigmoid import logistic_sigmoid_2
    return logistic_sigmoid_2(x)
def boost_bernoulli_b2n(n):
    from .special_functions.bernoulli import bernoulli_b2n_2
    return bernoulli_b2n_2(n)
def boost_tangent_t2n(n):
    from .special_functions.bernoulli import tangent_t2n_2
    return tangent_t2n_2(n)
def boost_fibonacci(n):
    from .special_functions.fibonacci import fibonacci_2
    return float(fibonacci_2(n))
def boost_prime(n):
    from .special_functions.prime import prime_2
    return float(prime_2(n))
def boost_prime_count(n):
    from .special_functions.detail.prime_sieve.options import prime_sieve_options
    return float(_own_prime_count(n, _agg(prime_sieve_options(), ('l1d_bytes', 'l2_bytes', 'sieve_bytes', 'max_threads', 'chunk_primes', 'range_strategy', 'probable_prime_only'), (0, 0, 0, 0, 524288, 0, False,))))
def boost_curve_through_points(points, method, closed, curve_points):
    from .interpolators.bezier_polynomial import bezier_polynomial
    from .interpolators.catmull_rom import catmull_rom
    from .interpolators.vector_barycentric_rational import vector_barycentric_rational
    p = []
    for r in points:
        if len(r) != 2 and len(r) != 3:
            raise _domain_error('Each point needs two or three coordinates')
        q = [r[0], r[1], r[2] if len(r) == 3 else 0.0]
        p.append(_cp(q))
    if len(p) < 4:
        raise _domain_error('At least four points are needed')
    if curve_points < 1:
        curve_points = 1
    a = []
    b = []
    def f1(t, x, d):
        u = [t, x[0], x[1], x[2]]
        v = [t, d[0], d[1], d[2]]
        a.append(_cp(u))
        b.append(_cp(v))
    put = f1
    if method == 0:
        c = catmull_rom(p, closed == 1, 0.5)
        m = c.max_parameter()
        for i in range(0, curve_points + 1):
            t = m if i == curve_points else _div(m * float(i), float(curve_points))
            put(t, c(t), c.prime(0.0 if closed == 1 and i == curve_points else t))
    elif method == 1:
        c2 = bezier_polynomial(p)
        for i2 in range(0, curve_points + 1):
            t2 = _div(float(i2), float(curve_points))
            put(t2, c2(t2), c2.prime(t2))
    else:
        s = []
        for i3 in range(len(p)):
            s.append(float(i3))
        m2 = s[-1]
        c3 = vector_barycentric_rational(s, p, 3)
        for i4 in range(0, curve_points + 1):
            t3 = m2 if i4 == curve_points else _div(m2 * float(i4), float(curve_points))
            x = [0.0]*3
            d = [0.0]*3
            c3.eval_with_prime(x, d, t3)
            put(t3, x, d)
    return [_cp(a), _cp(b)]
def boost_float_next(x):
    from .special_functions.next import float_next_2
    return float_next_2(x)
def boost_float_prior(x):
    from .special_functions.next import float_prior_2
    return float_prior_2(x)
def boost_nextafter(x, y):
    from .special_functions.next import nextafter_2
    return nextafter_2(x, y)
def boost_float_advance(x, n):
    from .special_functions.next import float_advance_2
    return float_advance_2(x, n)
def boost_float_distance(a, b):
    from .special_functions.next import float_distance_2
    return float_distance_2(a, b)
def boost_ulp(x):
    from .special_functions.ulp import ulp_2
    return ulp_2(x)
def boost_relative_difference(a, b):
    from .special_functions.relative_difference import relative_difference
    return relative_difference(a, b)
def boost_epsilon_difference(a, b):
    from .special_functions.relative_difference import epsilon_difference
    return epsilon_difference(a, b)
def boost_round(x):
    from .special_functions.round import round__3
    return round__3(x)
def boost_interpolate_bilinear(z, x0, dx, y0, dy, points):
    from .interpolators.bilinear_uniform import bilinear_uniform
    f = []
    for r in z:
        for v in r:
            f.append(v)
    nr = len(z)
    nc = len(z[0])
    s = bilinear_uniform(f, nr, nc, dx, dy, x0, y0)
    o = []
    for p in points:
        if len(p) != 2:
            raise _domain_error('Each point needs x and y')
        r2 = _cp(p)
        r2.append(s(p[0], p[1]))
        o.append(_cp(r2))
    return o
def boost_trunc(x):
    from .special_functions.trunc import trunc_5
    return trunc_5(x)
def boost_agm(a, g):
    from .tools.agm import agm
    return agm(a, g)
def boost_cardinal_b_spline(n, x):
    return bspl(n, 0, x)
def boost_cardinal_b_spline_prime(n, x):
    return bspl(n, 1, x)
def poly(c):
    from .tools.polynomial import polynomial
    return polynomial().init_3(c)
def boost_cardinal_b_spline_double_prime(n, x):
    return bspl(n, 2, x)
def boost_forward_cardinal_b_spline(n, x):
    return bspl(n, 3, x)
def boost_c_acos(z):
    from .complex.acos import acos
    return acos(z)
def boost_polynomial(A, B, operation, power):
    from .tools.polynomial import op_add_7, op_add_8, op_mul_9, op_sub_5, polynomial, pow__30, quotient_remainder
    a = poly(_cp(A))
    b = poly(_cp(B))
    r = polynomial().init()
    rem = []
    if operation == 0:
        r.op_assign(op_add_7(a, b))
    elif operation == 1:
        r.op_assign(op_sub_5(a, b))
    elif operation == 2:
        r.op_assign(op_mul_9(a, b))
    elif operation == 3:
        if b.size() == 0:
            raise _domain_error('The divisor is zero')
        q = quotient_remainder(a, b)
        r.op_assign_2(q[0])
        rem = _cp(q[1].data())
        if not rem:
            rem.append(0.0)
    elif operation == 4:
        r.op_assign(a.prime())
    elif operation == 5:
        r.op_assign(a.integrate())
    elif operation == 6:
        if power < 0:
            raise _domain_error('The power cannot be negative')
        r.op_assign(pow__30(polynomial().init_6(a), power))
    else:
        i = a.size()
        while (i, i := (i - 1) & 0xffffffffffffffff)[0] > 0:
            r.op_assign(op_mul_9(r, b))
            c = [(_t1 := a.op_item(i))[0][_t1[1]]]
            r.op_assign(op_add_8(r, poly(_cp(c))))
    v = _cp(r.data())
    if not v:
        v.append(0.0)
    return [_cp(v), _cp(rem)]
def boost_c_asin(z):
    from .complex.asin import asin
    return asin(z)
def boost_c_atan(z):
    from .complex.atan import atan
    return atan(z)
def boost_c_acosh(z):
    from .complex.acosh import acosh
    return acosh(z)
def boost_c_asinh(z):
    from .complex.asinh import asinh
    return asinh(z)
def boost_c_atanh(z):
    from .complex.atanh import atanh
    return atanh(z)
def boost_c_fabs(z):
    from .complex.fabs import fabs
    return fabs(z)
def boost_c_sinc_pi(z):
    from .special_functions.sinc import sinc_pi_3
    return sinc_pi_3(z)
def boost_polynomial_values(P, Q, x):
    from .tools.rational import evaluate_polynomial
    o = []
    for t in x:
        a = evaluate_polynomial((P, 0), t, len(P))
        if not (not Q):
            a = _div(a, evaluate_polynomial((Q, 0), t, len(Q)))
        r = [t, a]
        o.append(_cp(r))
    return o
def boost_c_sinhc_pi(z):
    from .special_functions.sinhc import sinhc_pi_3
    return sinhc_pi_3(z)
def boost_arcsine_pdf(x, lower, upper):
    from .distributions.arcsine import arcsine_distribution, pdf_arcsine
    d = arcsine_distribution().init(lower, upper)
    return pdf_arcsine(d, x)
def boost_chebyshev_transform(f, a, b, tolerance, curve_points):
    from .special_functions.chebyshev_transform import chebyshev_transform
    c = chebyshev_transform(f, a, b, tolerance, 16)
    t = sample((lambda x: c(x)), (lambda x: c.prime(x)), [], a, b, curve_points)
    return [_cp(c.coefficients()), c.integrate(), _cp(t[1])]
def boost_arcsine_logpdf(x, lower, upper):
    from .distributions.arcsine import arcsine_distribution
    from .distributions.detail.derived_accessors import logpdf_arcsine
    d = arcsine_distribution().init(lower, upper)
    return logpdf_arcsine(d, x)
def boost_arcsine_cdf(x, lower, upper):
    from .distributions.arcsine import arcsine_distribution, cdf_arcsine
    d = arcsine_distribution().init(lower, upper)
    return cdf_arcsine(d, x)
def boost_arcsine_logcdf(x, lower, upper):
    from .distributions.arcsine import arcsine_distribution
    from .distributions.detail.derived_accessors import logcdf_arcsine
    d = arcsine_distribution().init(lower, upper)
    return logcdf_arcsine(d, x)
def boost_chebyshev_series(c, a, b, x):
    from .special_functions.chebyshev import chebyshev_clenshaw_recurrence
    return chebyshev_clenshaw_recurrence((c, 0), len(c), a, b, x)
def boost_arcsine_sf(x, lower, upper):
    from .distributions.arcsine import arcsine_distribution, cdf_arcsine_complement
    from .distributions.complement import complement
    d = arcsine_distribution().init(lower, upper)
    return cdf_arcsine_complement(complement(d, x))
def boost_arcsine_quantile(prob, lower, upper):
    from .distributions.arcsine import arcsine_distribution, quantile_arcsine
    d = arcsine_distribution().init(lower, upper)
    return quantile_arcsine(d, prob)
def boost_legendre_p_zeros(n):
    from .special_functions.legendre import legendre_p_zeros_2
    return legendre_p_zeros_2(n)
def boost_arcsine_isf(tail, lower, upper):
    from .distributions.arcsine import arcsine_distribution, quantile_arcsine_complement
    from .distributions.complement import complement
    d = arcsine_distribution().init(lower, upper)
    return quantile_arcsine_complement(complement(d, tail))
def boost_arcsine_hazard(x, lower, upper):
    from .distributions.arcsine import arcsine_distribution
    from .distributions.detail.derived_accessors import hazard_arcsine
    d = arcsine_distribution().init(lower, upper)
    return hazard_arcsine(d, x)
def boost_legendre_stieltjes(m, x):
    from .special_functions.legendre_stieltjes import legendre_stieltjes
    e = legendre_stieltjes(m)
    return [e(x), e.prime(x), e.norm_sq(), e.zeros()]
def boost_arcsine_chf(x, lower, upper):
    from .distributions.arcsine import arcsine_distribution
    from .distributions.detail.derived_accessors import chf_arcsine
    d = arcsine_distribution().init(lower, upper)
    return chf_arcsine(d, x)
def boost_arcsine_distribution(lower, upper, points):
    from .distributions.arcsine import arcsine_distribution
    d = arcsine_distribution().init(lower, upper)
    return describe_arcsine(d, points, False)
def boost_hypergeometric_pfq(a, b, z):
    from .special_functions.hypergeometric_pFq import hypergeometric_pFq_2
    e = [0.0]
    r = hypergeometric_pFq_2(a, b, z, (e, 0))
    return [r, e[0]]
def boost_bernoulli_pdf(x, p):
    from .distributions.bernoulli import bernoulli_distribution, pdf_bernoulli
    d = bernoulli_distribution().init(p)
    return pdf_bernoulli(d, x)
def boost_bernoulli_logpdf(x, p):
    from .distributions.bernoulli import bernoulli_distribution
    from .distributions.detail.derived_accessors import logpdf_bernoulli
    d = bernoulli_distribution().init(p)
    return logpdf_bernoulli(d, x)
def boost_bernoulli_cdf(x, p):
    from .distributions.bernoulli import bernoulli_distribution, cdf_bernoulli
    d = bernoulli_distribution().init(p)
    return cdf_bernoulli(d, x)
def boost_series(term, first, kind, max_terms):
    from .tools.cohen_acceleration import cohen_acceleration
    from .tools.series import sum_series_23
    k = first
    def f1():
        nonlocal k
        return term(float((k, k := k + 1)[0]))
    g = [f1]
    if kind == 1:
        s = cohen_acceleration((g, 0), -1)
        return [s, k - first]
    h = _agg(G(), ('f', 'n'), (term, first,))
    m = [max_terms]
    s2 = sum_series_23(h, 2.220446049250313e-16, (m, 0))
    return [s2, _s32(m[0])]
def boost_bernoulli_logcdf(x, p):
    from .distributions.bernoulli import bernoulli_distribution
    from .distributions.detail.derived_accessors import logcdf_bernoulli
    d = bernoulli_distribution().init(p)
    return logcdf_bernoulli(d, x)
def boost_bernoulli_sf(x, p):
    from .distributions.bernoulli import bernoulli_distribution, cdf_bernoulli_complement
    from .distributions.complement import complement
    d = bernoulli_distribution().init(p)
    return cdf_bernoulli_complement(complement(d, x))
class G():
    _shared = ('f',)
    def __init__(self):
        self.f = None
        self.n = 0
    def __call__(self):
        return self.f(float(_postinc((self.__dict__, 'n'), 1)))
def boost_bernoulli_quantile(prob, p):
    from .distributions.bernoulli import bernoulli_distribution, quantile_bernoulli
    d = bernoulli_distribution().init(p)
    return quantile_bernoulli(d, prob)
def boost_bernoulli_isf(tail, p):
    from .distributions.bernoulli import bernoulli_distribution, quantile_bernoulli_complement
    from .distributions.complement import complement
    d = bernoulli_distribution().init(p)
    return quantile_bernoulli_complement(complement(d, tail))
def boost_continued_fraction(a, b, b0, max_terms):
    from .tools.fraction import continued_fraction_b
    g = _agg(G_2(), ('a', 'b', 'b0', 'n'), (a, b, b0, 0,))
    m = [max_terms]
    r = continued_fraction_b(g, 2.220446049250313e-16, (m, 0))
    return [r, _s32(m[0])]
def boost_bernoulli_hazard(x, p):
    from .distributions.bernoulli import bernoulli_distribution
    from .distributions.detail.derived_accessors import hazard_bernoulli
    d = bernoulli_distribution().init(p)
    return hazard_bernoulli(d, x)
class G_2():
    _shared = ('a', 'b')
    def __init__(self):
        self.a = None
        self.b = None
        self.b0 = 0.0
        self.n = 0
    def __call__(self):
        k = _postinc((self.__dict__, 'n'), 1)
        if k == 0:
            return [0.0, self.b0]
        return [self.a(float(k)), self.b(float(k))]
def boost_bernoulli_chf(x, p):
    from .distributions.bernoulli import bernoulli_distribution
    from .distributions.detail.derived_accessors import chf_bernoulli
    d = bernoulli_distribution().init(p)
    return chf_bernoulli(d, x)
def boost_bernoulli_distribution(p, points):
    from .distributions.bernoulli import bernoulli_distribution
    d = bernoulli_distribution().init(p)
    return describe_bernoulli(d, points, True)
def boost_number_expansion(x, kind):
    from .tools.centered_continued_fraction import centered_continued_fraction
    from .tools.engel_expansion import engel_expansion
    from .tools.luroth_expansion import luroth_expansion
    from .tools.simple_continued_fraction import simple_continued_fraction
    r = []
    if kind == 0:
        c = simple_continued_fraction(x)
        for d in c.partial_denominators():
            r.append(float(d))
    elif kind == 1:
        c2 = centered_continued_fraction(x)
        for d2 in c2.partial_denominators():
            r.append(float(d2))
    elif kind == 2:
        c3 = luroth_expansion(x)
        for d3 in c3.digits():
            r.append(float(d3))
    else:
        c4 = engel_expansion(x)
        for d4 in c4.digits():
            r.append(float(d4))
    return r
def boost_beta_pdf(x, alpha, beta):
    from .distributions.beta import beta_distribution, pdf_beta
    d = beta_distribution().init(alpha, beta)
    return pdf_beta(d, x)
def boost_beta_logpdf(x, alpha, beta):
    from .distributions.beta import beta_distribution
    from .distributions.detail.derived_accessors import logpdf_beta
    d = beta_distribution().init(alpha, beta)
    return logpdf_beta(d, x)
def boost_beta_cdf(x, alpha, beta):
    from .distributions.beta import beta_distribution, cdf_beta
    d = beta_distribution().init(alpha, beta)
    return cdf_beta(d, x)
def boost_beta_logcdf(x, alpha, beta):
    from .distributions.beta import beta_distribution, logcdf_beta
    d = beta_distribution().init(alpha, beta)
    return logcdf_beta(d, x)
def boost_primes(a, b):
    from .special_functions.detail.prime_sieve.options import prime_sieve_options
    p = []
    _own_prime_range(a, b, p, _agg(prime_sieve_options(), ('l1d_bytes', 'l2_bytes', 'sieve_bytes', 'max_threads', 'chunk_primes', 'range_strategy', 'probable_prime_only'), (0, 0, 0, 0, 524288, 0, False,)))
    return _slice((p, 0), (p, len(p)))
def boost_beta_sf(x, alpha, beta):
    from .distributions.beta import beta_distribution, cdf_beta_complement
    from .distributions.complement import complement
    d = beta_distribution().init(alpha, beta)
    return cdf_beta_complement(complement(d, x))
def boost_beta_quantile(prob, alpha, beta):
    from .distributions.beta import beta_distribution, quantile_beta
    d = beta_distribution().init(alpha, beta)
    return quantile_beta(d, prob)
def boost_condition_number(f, x):
    from .tools.condition_numbers import evaluation_condition_number
    return evaluation_condition_number(f, x)
def boost_beta_isf(tail, alpha, beta):
    from .distributions.beta import beta_distribution, quantile_beta_complement
    from .distributions.complement import complement
    d = beta_distribution().init(alpha, beta)
    return quantile_beta_complement(complement(d, tail))
def boost_beta_hazard(x, alpha, beta):
    from .distributions.beta import beta_distribution
    from .distributions.detail.derived_accessors import hazard_beta
    d = beta_distribution().init(alpha, beta)
    return hazard_beta(d, x)
def boost_bessel_zeros(function, order, first, count):
    from .special_functions.airy import airy_ai_zero_4, airy_bi_zero_4
    from .special_functions.bessel import cyl_bessel_j_zero_4, cyl_neumann_zero_4
    r = []
    if function == 0:
        cyl_bessel_j_zero_4(order, first, count, _back_inserter(r))
    elif function == 1:
        cyl_neumann_zero_4(order, first, count, _back_inserter(r))
    elif function == 2:
        airy_ai_zero_4(first, count, _back_inserter(r))
    else:
        airy_bi_zero_4(first, count, _back_inserter(r))
    return r
def boost_beta_chf(x, alpha, beta):
    from .distributions.beta import beta_distribution
    from .distributions.detail.derived_accessors import chf_beta
    d = beta_distribution().init(alpha, beta)
    return chf_beta(d, x)
def boost_beta_distribution(alpha, beta, points):
    from .distributions.beta import beta_distribution
    d = beta_distribution().init(alpha, beta)
    return describe_beta(d, points, False)
def boost_jacobi_elliptic(k, u):
    from .special_functions.jacobi_elliptic import jacobi_elliptic_2
    c = [0.0]
    d = [0.0]
    s = jacobi_elliptic_2(k, u, (c, 0), (d, 0))
    return [s, c[0], d[0]]
def boost_binomial_pdf(x, n, p):
    from .distributions.binomial import binomial_distribution, pdf_binomial
    d = binomial_distribution().init(n, p)
    return pdf_binomial(d, x)
def boost_binomial_logpdf(x, n, p):
    from .distributions.binomial import binomial_distribution
    from .distributions.detail.derived_accessors import logpdf_binomial
    d = binomial_distribution().init(n, p)
    return logpdf_binomial(d, x)
def boost_logsumexp(x):
    from .special_functions.logsumexp import logsumexp_2
    return logsumexp_2(x)
def boost_binomial_cdf(x, n, p):
    from .distributions.binomial import binomial_distribution, cdf_binomial
    d = binomial_distribution().init(n, p)
    return cdf_binomial(d, x)
def daub(refine, n):
    from .special_functions.daubechies_scaling import daubechies_scaling
    from .special_functions.daubechies_wavelet import daubechies_wavelet
    phi = daubechies_scaling(refine)
    psi = daubechies_wavelet().init(refine)
    o = []
    a = min(phi.support()[0], psi.support()[0])
    b = max(phi.support()[1], psi.support()[1])
    for i in range(0, n + 1):
        x = a + _div((b - a) * float(i), float(n))
        r = [x, phi(x), psi(x)]
        o.append(_cp(r))
    return o
def daub_2(refine, n):
    from .special_functions.daubechies_scaling import daubechies_scaling_2
    from .special_functions.daubechies_wavelet import daubechies_wavelet_2
    phi = daubechies_scaling_2(refine)
    psi = daubechies_wavelet_2().init(refine)
    o = []
    a = min(phi.support()[0], psi.support()[0])
    b = max(phi.support()[1], psi.support()[1])
    for i in range(0, n + 1):
        x = a + _div((b - a) * float(i), float(n))
        r = [x, phi(x), psi(x)]
        o.append(_cp(r))
    return o
def daub_3(refine, n):
    from .special_functions.daubechies_scaling import daubechies_scaling_3
    from .special_functions.daubechies_wavelet import daubechies_wavelet_3
    phi = daubechies_scaling_3(refine)
    psi = daubechies_wavelet_3().init(refine)
    o = []
    a = min(phi.support()[0], psi.support()[0])
    b = max(phi.support()[1], psi.support()[1])
    for i in range(0, n + 1):
        x = a + _div((b - a) * float(i), float(n))
        r = [x, phi(x), psi(x)]
        o.append(_cp(r))
    return o
def daub_4(refine, n):
    from .special_functions.daubechies_scaling import daubechies_scaling_4
    from .special_functions.daubechies_wavelet import daubechies_wavelet_4
    phi = daubechies_scaling_4(refine)
    psi = daubechies_wavelet_4().init(refine)
    o = []
    a = min(phi.support()[0], psi.support()[0])
    b = max(phi.support()[1], psi.support()[1])
    for i in range(0, n + 1):
        x = a + _div((b - a) * float(i), float(n))
        r = [x, phi(x), psi(x)]
        o.append(_cp(r))
    return o
def daub_5(refine, n):
    from .special_functions.daubechies_scaling import daubechies_scaling_5
    from .special_functions.daubechies_wavelet import daubechies_wavelet_5
    phi = daubechies_scaling_5(refine)
    psi = daubechies_wavelet_5().init(refine)
    o = []
    a = min(phi.support()[0], psi.support()[0])
    b = max(phi.support()[1], psi.support()[1])
    for i in range(0, n + 1):
        x = a + _div((b - a) * float(i), float(n))
        r = [x, phi(x), psi(x)]
        o.append(_cp(r))
    return o
def daub_6(refine, n):
    from .special_functions.daubechies_scaling import daubechies_scaling_6
    from .special_functions.daubechies_wavelet import daubechies_wavelet_6
    phi = daubechies_scaling_6(refine)
    psi = daubechies_wavelet_6().init(refine)
    o = []
    a = min(phi.support()[0], psi.support()[0])
    b = max(phi.support()[1], psi.support()[1])
    for i in range(0, n + 1):
        x = a + _div((b - a) * float(i), float(n))
        r = [x, phi(x), psi(x)]
        o.append(_cp(r))
    return o
def daub_7(refine, n):
    from .special_functions.daubechies_scaling import daubechies_scaling_7
    from .special_functions.daubechies_wavelet import daubechies_wavelet_7
    phi = daubechies_scaling_7(refine)
    psi = daubechies_wavelet_7(refine)
    o = []
    a = min(phi.support()[0], psi.support()[0])
    b = max(phi.support()[1], psi.support()[1])
    for i in range(0, n + 1):
        x = a + _div((b - a) * float(i), float(n))
        r = [x, phi(x), psi(x)]
        o.append(_cp(r))
    return o
def boost_binomial_logcdf(x, n, p):
    from .distributions.binomial import binomial_distribution, logcdf_binomial
    d = binomial_distribution().init(n, p)
    return logcdf_binomial(d, x)
def boost_binomial_sf(x, n, p):
    from .distributions.binomial import binomial_distribution, cdf_binomial_complement
    from .distributions.complement import complement
    d = binomial_distribution().init(n, p)
    return cdf_binomial_complement(complement(d, x))
def boost_daubechies(vanishing_moments, refinements, curve_points):
    if curve_points < 1:
        curve_points = 1
    if refinements < 1 or refinements > 12:
        raise _domain_error('Use 1 to 12 refinements')
    if vanishing_moments == 0:
        return daub(refinements, curve_points)
    elif vanishing_moments == 1:
        return daub_2(refinements, curve_points)
    elif vanishing_moments == 2:
        return daub_3(refinements, curve_points)
    elif vanishing_moments == 3:
        return daub_4(refinements, curve_points)
    elif vanishing_moments == 4:
        return daub_5(refinements, curve_points)
    elif vanishing_moments == 5:
        return daub_6(refinements, curve_points)
    else:
        return daub_7(refinements, curve_points)
def boost_binomial_quantile(prob, n, p):
    from .distributions.binomial import binomial_distribution, quantile_binomial
    d = binomial_distribution().init(n, p)
    return quantile_binomial(d, prob)
def boost_binomial_isf(tail, n, p):
    from .distributions.binomial import binomial_distribution, quantile_binomial_complement
    from .distributions.complement import complement
    d = binomial_distribution().init(n, p)
    return quantile_binomial_complement(complement(d, tail))
def daubf(w, n):
    from .filters.daubechies import daubechies_scaling_filter, daubechies_wavelet_filter
    from .special_functions.fourier_transform_daubechies import fourier_transform_daubechies_scaling, fourier_transform_daubechies_wavelet
    a = []
    b = []
    for x in daubechies_scaling_filter():
        a.append(x)
    for x2 in daubechies_wavelet_filter():
        b.append(x2)
    o = []
    for i in range(0, n + 1):
        x3 = _div(w * float(i), float(n))
        f = fourier_transform_daubechies_scaling(x3)
        g = fourier_transform_daubechies_wavelet(x3)
        r = [x3, abs(f), abs(g), f.real, f.imag, g.real, g.imag]
        o.append(_cp(r))
    return [_cp(a), _cp(b), _cp(o)]
def daubf_2(w, n):
    from .filters.daubechies import daubechies_scaling_filter_2, daubechies_wavelet_filter_2
    from .special_functions.fourier_transform_daubechies import fourier_transform_daubechies_scaling_2, fourier_transform_daubechies_wavelet_2
    a = []
    b = []
    for x in daubechies_scaling_filter_2():
        a.append(x)
    for x2 in daubechies_wavelet_filter_2():
        b.append(x2)
    o = []
    for i in range(0, n + 1):
        x3 = _div(w * float(i), float(n))
        f = fourier_transform_daubechies_scaling_2(x3)
        g = fourier_transform_daubechies_wavelet_2(x3)
        r = [x3, abs(f), abs(g), f.real, f.imag, g.real, g.imag]
        o.append(_cp(r))
    return [_cp(a), _cp(b), _cp(o)]
def daubf_3(w, n):
    from .filters.daubechies import daubechies_scaling_filter_3, daubechies_wavelet_filter_3
    from .special_functions.fourier_transform_daubechies import fourier_transform_daubechies_scaling_3, fourier_transform_daubechies_wavelet_3
    a = []
    b = []
    for x in daubechies_scaling_filter_3():
        a.append(x)
    for x2 in daubechies_wavelet_filter_3():
        b.append(x2)
    o = []
    for i in range(0, n + 1):
        x3 = _div(w * float(i), float(n))
        f = fourier_transform_daubechies_scaling_3(x3)
        g = fourier_transform_daubechies_wavelet_3(x3)
        r = [x3, abs(f), abs(g), f.real, f.imag, g.real, g.imag]
        o.append(_cp(r))
    return [_cp(a), _cp(b), _cp(o)]
def daubf_4(w, n):
    from .filters.daubechies import daubechies_scaling_filter_4, daubechies_wavelet_filter_4
    from .special_functions.fourier_transform_daubechies import fourier_transform_daubechies_scaling_4, fourier_transform_daubechies_wavelet_4
    a = []
    b = []
    for x in daubechies_scaling_filter_4():
        a.append(x)
    for x2 in daubechies_wavelet_filter_4():
        b.append(x2)
    o = []
    for i in range(0, n + 1):
        x3 = _div(w * float(i), float(n))
        f = fourier_transform_daubechies_scaling_4(x3)
        g = fourier_transform_daubechies_wavelet_4(x3)
        r = [x3, abs(f), abs(g), f.real, f.imag, g.real, g.imag]
        o.append(_cp(r))
    return [_cp(a), _cp(b), _cp(o)]
def daubf_5(w, n):
    from .filters.daubechies import daubechies_scaling_filter_5, daubechies_wavelet_filter_5
    from .special_functions.fourier_transform_daubechies import fourier_transform_daubechies_scaling_5, fourier_transform_daubechies_wavelet_5
    a = []
    b = []
    for x in daubechies_scaling_filter_5():
        a.append(x)
    for x2 in daubechies_wavelet_filter_5():
        b.append(x2)
    o = []
    for i in range(0, n + 1):
        x3 = _div(w * float(i), float(n))
        f = fourier_transform_daubechies_scaling_5(x3)
        g = fourier_transform_daubechies_wavelet_5(x3)
        r = [x3, abs(f), abs(g), f.real, f.imag, g.real, g.imag]
        o.append(_cp(r))
    return [_cp(a), _cp(b), _cp(o)]
def daubf_6(w, n):
    from .filters.daubechies import daubechies_scaling_filter_6, daubechies_wavelet_filter_6
    from .special_functions.fourier_transform_daubechies import fourier_transform_daubechies_scaling_6, fourier_transform_daubechies_wavelet_6
    a = []
    b = []
    for x in daubechies_scaling_filter_6():
        a.append(x)
    for x2 in daubechies_wavelet_filter_6():
        b.append(x2)
    o = []
    for i in range(0, n + 1):
        x3 = _div(w * float(i), float(n))
        f = fourier_transform_daubechies_scaling_6(x3)
        g = fourier_transform_daubechies_wavelet_6(x3)
        r = [x3, abs(f), abs(g), f.real, f.imag, g.real, g.imag]
        o.append(_cp(r))
    return [_cp(a), _cp(b), _cp(o)]
def daubf_7(w, n):
    from .filters.daubechies import daubechies_scaling_filter_7, daubechies_wavelet_filter_7
    from .special_functions.fourier_transform_daubechies import fourier_transform_daubechies_scaling_7, fourier_transform_daubechies_wavelet_7
    a = []
    b = []
    for x in daubechies_scaling_filter_7():
        a.append(x)
    for x2 in daubechies_wavelet_filter_7():
        b.append(x2)
    o = []
    for i in range(0, n + 1):
        x3 = _div(w * float(i), float(n))
        f = fourier_transform_daubechies_scaling_7(x3)
        g = fourier_transform_daubechies_wavelet_7(x3)
        r = [x3, abs(f), abs(g), f.real, f.imag, g.real, g.imag]
        o.append(_cp(r))
    return [_cp(a), _cp(b), _cp(o)]
def boost_binomial_hazard(x, n, p):
    from .distributions.binomial import binomial_distribution
    from .distributions.detail.derived_accessors import hazard_binomial
    d = binomial_distribution().init(n, p)
    return hazard_binomial(d, x)
def boost_binomial_chf(x, n, p):
    from .distributions.binomial import binomial_distribution
    from .distributions.detail.derived_accessors import chf_binomial
    d = binomial_distribution().init(n, p)
    return chf_binomial(d, x)
def boost_binomial_distribution(n, p, points):
    from .distributions.binomial import binomial_distribution
    d = binomial_distribution().init(n, p)
    return describe_binomial(d, points, True)
def boost_daubechies_filters(vanishing_moments, omega_max, curve_points):
    if curve_points < 1:
        curve_points = 1
    if vanishing_moments == 0:
        return daubf(omega_max, curve_points)
    elif vanishing_moments == 1:
        return daubf_2(omega_max, curve_points)
    elif vanishing_moments == 2:
        return daubf_3(omega_max, curve_points)
    elif vanishing_moments == 3:
        return daubf_4(omega_max, curve_points)
    elif vanishing_moments == 4:
        return daubf_5(omega_max, curve_points)
    elif vanishing_moments == 5:
        return daubf_6(omega_max, curve_points)
    else:
        return daubf_7(omega_max, curve_points)
def boost_cauchy_pdf(x, location, scale):
    from .distributions.cauchy import cauchy_distribution, pdf_cauchy
    d = cauchy_distribution().init(location, scale)
    return pdf_cauchy(d, x)
def boost_cauchy_logpdf(x, location, scale):
    from .distributions.cauchy import cauchy_distribution
    from .distributions.detail.derived_accessors import logpdf_cauchy
    d = cauchy_distribution().init(location, scale)
    return logpdf_cauchy(d, x)
def boost_cauchy_cdf(x, location, scale):
    from .distributions.cauchy import cauchy_distribution, cdf_cauchy
    d = cauchy_distribution().init(location, scale)
    return cdf_cauchy(d, x)
def boost_fft(x, direction):
    from .tools.fft import fft
    p = fft().init(len(x))
    v = _cp(x)
    if direction == 0:
        p.transform(v)
    else:
        p.inverse_transform(v)
    o = []
    for i in range(len(v)):
        r = [float(i), v[i].real, v[i].imag, abs(v[i]), _atan2(v[i].imag, v[i].real)]
        o.append(_cp(r))
    return o
def boost_cauchy_logcdf(x, location, scale):
    from .distributions.cauchy import cauchy_distribution
    from .distributions.detail.derived_accessors import logcdf_cauchy
    d = cauchy_distribution().init(location, scale)
    return logcdf_cauchy(d, x)
def boost_cauchy_sf(x, location, scale):
    from .distributions.cauchy import cauchy_distribution, cdf_cauchy_complement
    from .distributions.complement import complement
    d = cauchy_distribution().init(location, scale)
    return cdf_cauchy_complement(complement(d, x))
def boost_norms(v, p):
    from .tools.norms import l0_pseudo_norm_2, l1_norm_2, l2_norm_2, lp_norm_2, sup_norm_2, total_variation_2
    return [total_variation_2(v), sup_norm_2(v), l1_norm_2(v), l2_norm_2(v), _s32(l0_pseudo_norm_2(v)), lp_norm_2(v, p)]
def boost_cauchy_quantile(prob, location, scale):
    from .distributions.cauchy import cauchy_distribution, quantile_cauchy
    d = cauchy_distribution().init(location, scale)
    return quantile_cauchy(d, prob)
def boost_cauchy_isf(tail, location, scale):
    from .distributions.cauchy import cauchy_distribution, quantile_cauchy_complement
    from .distributions.complement import complement
    d = cauchy_distribution().init(location, scale)
    return quantile_cauchy_complement(complement(d, tail))
def boost_distances(u, v, p):
    from .tools.norms import hamming_distance_2, l1_distance_2, l2_distance_2, lp_distance_2, sup_distance_2
    same(u, v)
    return [sup_distance_2(u, v), l1_distance_2(u, v), l2_distance_2(u, v), _s32(hamming_distance_2(u, v)), lp_distance_2(u, v, p)]
def boost_cauchy_hazard(x, location, scale):
    from .distributions.cauchy import cauchy_distribution
    from .distributions.detail.derived_accessors import hazard_cauchy
    d = cauchy_distribution().init(location, scale)
    return hazard_cauchy(d, x)
def hyper_op(a, b, op, n):
    from .quaternion import conj_2, cos_2, cosh_2, exp_2, op_add_5, op_div_4, op_mul_8, op_sub_3, pow__2, sin_2, sinh_2, tan_2, tanh_2
    if op == 0:
        return op_add_5(a, b)
    elif op == 1:
        return op_sub_3(a, b)
    elif op == 2:
        return op_mul_8(a, b)
    elif op == 3:
        return op_div_4(a, b)
    elif op == 4:
        return conj_2(a)
    elif op == 5:
        return exp_2(a)
    elif op == 6:
        return cos_2(a)
    elif op == 7:
        return sin_2(a)
    elif op == 8:
        return tan_2(a)
    elif op == 9:
        return cosh_2(a)
    elif op == 10:
        return sinh_2(a)
    elif op == 11:
        return tanh_2(a)
    else:
        return pow__2(a, n)
def hyper_op_2(a, b, op, n):
    from .octonion import conj, cos, cosh, exp, op_add_3, op_div, op_mul_5, op_sub, pow_, sin, sinh, tan, tanh
    if op == 0:
        return op_add_3(a, b)
    elif op == 1:
        return op_sub(a, b)
    elif op == 2:
        return op_mul_5(a, b)
    elif op == 3:
        return op_div(a, b)
    elif op == 4:
        return conj(a)
    elif op == 5:
        return exp(a)
    elif op == 6:
        return cos(a)
    elif op == 7:
        return sin(a)
    elif op == 8:
        return tan(a)
    elif op == 9:
        return cosh(a)
    elif op == 10:
        return sinh(a)
    elif op == 11:
        return tanh(a)
    else:
        return pow_(a, n)
def boost_cauchy_chf(x, location, scale):
    from .distributions.cauchy import cauchy_distribution
    from .distributions.detail.derived_accessors import chf_cauchy
    d = cauchy_distribution().init(location, scale)
    return chf_cauchy(d, x)
def boost_cauchy_distribution(location, scale, points):
    from .distributions.cauchy import cauchy_distribution
    d = cauchy_distribution().init(location, scale)
    return describe_cauchy(d, points, False)
def boost_chi_squared_pdf(x, df):
    from .distributions.chi_squared import chi_squared_distribution, pdf_chi_squared
    d = chi_squared_distribution().init(df)
    return pdf_chi_squared(d, x)
def boost_quaternion(a, b, operation, n):
    from .quaternion import abs__2, quaternion
    if len(a) != 4:
        raise _domain_error('A quaternion has four components')
    if not b:
        _resize(b, 4, lambda: 0.0)
    if len(b) != 4:
        raise _domain_error('A quaternion has four components')
    x = quaternion().init(a[0], a[1], a[2], a[3])
    y = quaternion().init(b[0], b[1], b[2], b[3])
    r = hyper_op(x, y, operation, n)
    v = [r.R_component_1(), r.R_component_2(), r.R_component_3(), r.R_component_4()]
    return [_cp(v), abs__2(r)]
def boost_chi_squared_logpdf(x, df):
    from .distributions.chi_squared import chi_squared_distribution
    from .distributions.detail.derived_accessors import logpdf_chi_squared
    d = chi_squared_distribution().init(df)
    return logpdf_chi_squared(d, x)
def boost_chi_squared_cdf(x, df):
    from .distributions.chi_squared import cdf_chi_squared, chi_squared_distribution
    d = chi_squared_distribution().init(df)
    return cdf_chi_squared(d, x)
def boost_chi_squared_logcdf(x, df):
    from .distributions.chi_squared import chi_squared_distribution, logcdf_chi_squared
    d = chi_squared_distribution().init(df)
    return logcdf_chi_squared(d, x)
def boost_octonion(a, b, operation, n):
    from .octonion import abs_, octonion
    if len(a) != 8:
        raise _domain_error('An octonion has eight components')
    if not b:
        _resize(b, 8, lambda: 0.0)
    if len(b) != 8:
        raise _domain_error('An octonion has eight components')
    x = octonion(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7])
    y = octonion(b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7])
    r = hyper_op_2(x, y, operation, n)
    v = [r.R_component_1(), r.R_component_2(), r.R_component_3(), r.R_component_4(), r.R_component_5(), r.R_component_6(), r.R_component_7(), r.R_component_8()]
    return [_cp(v), abs_(r)]
def boost_chi_squared_sf(x, df):
    from .distributions.chi_squared import cdf_chi_squared_complement, chi_squared_distribution
    from .distributions.complement import complement
    d = chi_squared_distribution().init(df)
    return cdf_chi_squared_complement(complement(d, x))
def boost_chi_squared_quantile(prob, df):
    from .distributions.chi_squared import chi_squared_distribution, quantile_chi_squared
    d = chi_squared_distribution().init(df)
    return quantile_chi_squared(d, prob)
def boost_chi_squared_isf(tail, df):
    from .distributions.chi_squared import chi_squared_distribution, quantile_chi_squared_complement
    from .distributions.complement import complement
    d = chi_squared_distribution().init(df)
    return quantile_chi_squared_complement(complement(d, tail))
def boost_chi_squared_hazard(x, df):
    from .distributions.chi_squared import chi_squared_distribution
    from .distributions.detail.derived_accessors import hazard_chi_squared
    d = chi_squared_distribution().init(df)
    return hazard_chi_squared(d, x)
def boost_statistics(v):
    from .statistics.signal_statistics import hoyer_sparsity_2
    from .statistics.univariate_statistics import excess_kurtosis_2, gini_coefficient_2, interquartile_range_2, kurtosis_2, mean_4, median_2, median_absolute_deviation_2, mode_2, sample_variance_2, skewness_3, variance_3
    if len(v) < 2:
        raise _domain_error('At least two values are needed')
    a = _cp(v)
    b = _cp(v)
    c = _cp(v)
    d = _cp(v)
    e = _cp(v)
    _sort((e, 0), (e, len(e)))
    m = []
    mode_2((e, 0), (e, len(e)), _back_inserter(m))
    _sort((d, 0), (d, len(d)))
    sv = sample_variance_2(v)
    g = gini_coefficient_2(d) if d[0] >= 0.0 and d[-1] > 0.0 else _nan
    return [_s32(len(v)), mean_4(v), median_2(a), _cp(m), variance_3(v), sv, _sqrt(sv), skewness_3(v), kurtosis_2(v), excess_kurtosis_2(v), median_absolute_deviation_2(b, _nan), interquartile_range_2(c), g, hoyer_sparsity_2(v)]
def boost_chi_squared_chf(x, df):
    from .distributions.chi_squared import chi_squared_distribution
    from .distributions.detail.derived_accessors import chf_chi_squared
    d = chi_squared_distribution().init(df)
    return chf_chi_squared(d, x)
def boost_chi_squared_distribution(df, points):
    from .distributions.chi_squared import chi_squared_distribution
    d = chi_squared_distribution().init(df)
    return describe_chi_squared(d, points, False)
def boost_exponential_pdf(x, lambda_):
    from .distributions.exponential import exponential_distribution, pdf_exponential
    d = exponential_distribution().init(lambda_)
    return pdf_exponential(d, x)
def boost_correlation(x, y):
    from .statistics.bivariate_statistics import correlation_coefficient_2, means_and_covariance_2
    from .statistics.chatterjee_correlation import chatterjee_correlation
    from .statistics.linear_regression import simple_ordinary_least_squares_with_R_squared
    same(x, y)
    m = means_and_covariance_2(x, y)
    l = simple_ordinary_least_squares_with_R_squared(x, y)
    q = []
    for i in range(len(x)):
        q.append([x[i], y[i]])
    _sort((q, 0), (q, len(q)))
    u = []
    v = []
    for p in q:
        u.append(p[0])
        v.append(p[1])
    f = []
    for i2 in range(len(u)):
        r = [u[i2], v[i2], l[0] + l[1] * u[i2]]
        f.append(_cp(r))
    return [m[0], m[1], m[2], correlation_coefficient_2(x, y), chatterjee_correlation(u, v), l[0], l[1], l[2], _cp(f)]
def boost_exponential_logpdf(x, lambda_):
    from .distributions.exponential import exponential_distribution, logpdf_exponential
    d = exponential_distribution().init(lambda_)
    return logpdf_exponential(d, x)
def boost_exponential_cdf(x, lambda_):
    from .distributions.exponential import cdf_exponential, exponential_distribution
    d = exponential_distribution().init(lambda_)
    return cdf_exponential(d, x)
def boost_exponential_logcdf(x, lambda_):
    from .distributions.exponential import exponential_distribution, logcdf_exponential
    d = exponential_distribution().init(lambda_)
    return logcdf_exponential(d, x)
def boost_exponential_sf(x, lambda_):
    from .distributions.complement import complement
    from .distributions.exponential import cdf_exponential_complement, exponential_distribution
    d = exponential_distribution().init(lambda_)
    return cdf_exponential_complement(complement(d, x))
def boost_mean_test(x, y, assumed_mean, test):
    from .statistics.t_test import one_sample_t_test, paired_samples_t_test, two_sample_t_test
    from .statistics.z_test import one_sample_z_test, two_sample_z_test
    r = [0.0, 0.0]
    if len(x) < 2 or (((test == 1 or test == 2) or test == 4) and len(y) < 2):
        raise _domain_error('Each sample needs at least two values')
    if test == 0:
        r = one_sample_t_test(x, assumed_mean)
    elif test == 1:
        r = two_sample_t_test(x, y)
    elif test == 2:
        same(x, y)
        r = paired_samples_t_test(x, y)
    elif test == 3:
        r = one_sample_z_test(x, assumed_mean)
    else:
        r = two_sample_z_test(x, y)
    return [r[0], r[1]]
def boost_exponential_quantile(prob, lambda_):
    from .distributions.exponential import exponential_distribution, quantile_exponential
    d = exponential_distribution().init(lambda_)
    return quantile_exponential(d, prob)
def boost_exponential_isf(tail, lambda_):
    from .distributions.complement import complement
    from .distributions.exponential import exponential_distribution, quantile_exponential_complement
    d = exponential_distribution().init(lambda_)
    return quantile_exponential_complement(complement(d, tail))
def boost_exponential_hazard(x, lambda_):
    from .distributions.detail.derived_accessors import hazard_exponential
    from .distributions.exponential import exponential_distribution
    d = exponential_distribution().init(lambda_)
    return hazard_exponential(d, x)
def boost_exponential_chf(x, lambda_):
    from .distributions.detail.derived_accessors import chf_exponential
    from .distributions.exponential import exponential_distribution
    d = exponential_distribution().init(lambda_)
    return chf_exponential(d, x)
def boost_sequence_tests(v, lags):
    from .statistics.anderson_darling import anderson_darling_normality_statistic
    from .statistics.ljung_box import ljung_box_2
    from .statistics.runs_test import runs_above_and_below_median
    from .statistics.univariate_statistics import mean_4, sample_variance_2
    if len(v) < 4:
        raise _domain_error('At least four values are needed')
    l = ljung_box_2(v, lags, 0)
    r = runs_above_and_below_median(v)
    s = _cp(v)
    _sort((s, 0), (s, len(s)))
    m = mean_4(v)
    d = _sqrt(sample_variance_2(v))
    return [l[0], l[1], r[0], r[1], anderson_darling_normality_statistic(s, m, d)]
def boost_exponential_distribution(lambda_, points):
    from .distributions.exponential import exponential_distribution
    d = exponential_distribution().init(lambda_)
    return describe_exponential(d, points, False)
def boost_extreme_value_pdf(x, location, scale):
    from .distributions.extreme_value import extreme_value_distribution, pdf_extreme_value
    d = extreme_value_distribution().init(location, scale)
    return pdf_extreme_value(d, x)
def boost_extreme_value_logpdf(x, location, scale):
    from .distributions.extreme_value import extreme_value_distribution, logpdf_extreme_value
    d = extreme_value_distribution().init(location, scale)
    return logpdf_extreme_value(d, x)
def boost_signal_to_noise(signal, noisy):
    from .statistics.signal_statistics import m2m4_snr_estimator_db, mean_invariant_oracle_snr_db, oracle_snr_db
    same(signal, noisy)
    return [oracle_snr_db(signal, noisy), mean_invariant_oracle_snr_db(signal, noisy), m2m4_snr_estimator_db(noisy, 1.0, 3.0)]
def boost_extreme_value_cdf(x, location, scale):
    from .distributions.extreme_value import cdf_extreme_value, extreme_value_distribution
    d = extreme_value_distribution().init(location, scale)
    return cdf_extreme_value(d, x)
def boost_extreme_value_logcdf(x, location, scale):
    from .distributions.extreme_value import extreme_value_distribution, logcdf_extreme_value
    d = extreme_value_distribution().init(location, scale)
    return logcdf_extreme_value(d, x)
def boost_probability_limits(trials, successes, confidence, model):
    from .distributions.binomial import binomial_distribution_find_lower_bound_on_p, binomial_distribution_find_upper_bound_on_p
    from .distributions.geometric import geometric_distribution_find_lower_bound_on_p, geometric_distribution_find_upper_bound_on_p
    from .distributions.negative_binomial import negative_binomial_distribution_find_lower_bound_on_p, negative_binomial_distribution_find_upper_bound_on_p
    a = (1.0 - confidence)/2.0
    if not (a > 0.0 and a < 0.5):
        raise _domain_error('The confidence must be between 0 and 1')
    l = 0.0
    u = 0.0
    if model == 0:
        l = binomial_distribution_find_lower_bound_on_p(trials, successes, a, 0)
        u = binomial_distribution_find_upper_bound_on_p(trials, successes, a, 0)
    elif model == 1:
        l = binomial_distribution_find_lower_bound_on_p(trials, successes, a, 1)
        u = binomial_distribution_find_upper_bound_on_p(trials, successes, a, 1)
    elif model == 2:
        l = negative_binomial_distribution_find_lower_bound_on_p(trials, successes, a)
        u = negative_binomial_distribution_find_upper_bound_on_p(trials, successes, a)
    else:
        l = geometric_distribution_find_lower_bound_on_p(trials, a)
        u = geometric_distribution_find_upper_bound_on_p(trials, a)
    return [l, u]
def boost_extreme_value_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.extreme_value import cdf_extreme_value_complement, extreme_value_distribution
    d = extreme_value_distribution().init(location, scale)
    return cdf_extreme_value_complement(complement(d, x))
def boost_extreme_value_quantile(prob, location, scale):
    from .distributions.extreme_value import extreme_value_distribution, quantile_extreme_value
    d = extreme_value_distribution().init(location, scale)
    return quantile_extreme_value(d, prob)
def boost_extreme_value_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.extreme_value import extreme_value_distribution, quantile_extreme_value_complement
    d = extreme_value_distribution().init(location, scale)
    return quantile_extreme_value_complement(complement(d, tail))
def boost_extreme_value_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_extreme_value
    from .distributions.extreme_value import extreme_value_distribution
    d = extreme_value_distribution().init(location, scale)
    return hazard_extreme_value(d, x)
def boost_extreme_value_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_extreme_value
    from .distributions.extreme_value import extreme_value_distribution
    d = extreme_value_distribution().init(location, scale)
    return chf_extreme_value(d, x)
def boost_sample_size(problem, difference, deviation, alpha, beta, events, probability):
    from .distributions.binomial import binomial_distribution_find_maximum_number_of_trials, binomial_distribution_find_minimum_number_of_trials
    from .distributions.chi_squared import chi_squared_distribution_find_degrees_of_freedom
    from .distributions.students_t import students_t_distribution_find_degrees_of_freedom
    if problem == 0:
        return _ceil(students_t_distribution_find_degrees_of_freedom(difference, alpha, beta, deviation, 0.0)) + 1.0
    if problem == 1:
        return _ceil(chi_squared_distribution_find_degrees_of_freedom(difference, alpha, beta, deviation, 100.0)) + 1.0
    if problem == 2:
        return _ceil(binomial_distribution_find_minimum_number_of_trials(events, probability, alpha))
    return _floor(binomial_distribution_find_maximum_number_of_trials(events, probability, alpha))
def boost_extreme_value_distribution(location, scale, points):
    from .distributions.extreme_value import extreme_value_distribution
    d = extreme_value_distribution().init(location, scale)
    return describe_extreme_value(d, points, False)
def boost_fisher_f_pdf(x, df1, df2):
    from .distributions.fisher_f import fisher_f_distribution, pdf_fisher_f
    d = fisher_f_distribution().init(df1, df2)
    return pdf_fisher_f(d, x)
def boost_fisher_f_logpdf(x, df1, df2):
    from .distributions.detail.derived_accessors import logpdf_fisher_f
    from .distributions.fisher_f import fisher_f_distribution
    d = fisher_f_distribution().init(df1, df2)
    return logpdf_fisher_f(d, x)
def boost_fisher_f_cdf(x, df1, df2):
    from .distributions.fisher_f import cdf_fisher_f, fisher_f_distribution
    d = fisher_f_distribution().init(df1, df2)
    return cdf_fisher_f(d, x)
def boost_fisher_f_logcdf(x, df1, df2):
    from .distributions.fisher_f import fisher_f_distribution, logcdf_fisher_f
    d = fisher_f_distribution().init(df1, df2)
    return logcdf_fisher_f(d, x)
def boost_find_parameter(distribution, find, z, probability, other):
    from .distributions.find_location import find_location_5, find_location_6, find_location_7, find_location_8
    from .distributions.find_scale import find_scale_5, find_scale_6, find_scale_7, find_scale_8
    _t1 = distribution * 2 + find
    if _t1 == 0:
        return find_location_5(z, probability, other)
    elif _t1 == 1:
        return find_scale_5(z, probability, other)
    elif _t1 == 2:
        return find_location_6(z, probability, other)
    elif _t1 == 3:
        return find_scale_6(z, probability, other)
    elif _t1 == 4:
        return find_location_7(z, probability, other)
    elif _t1 == 5:
        return find_scale_7(z, probability, other)
    elif _t1 == 6:
        return find_location_8(z, probability, other)
    else:
        return find_scale_8(z, probability, other)
def boost_fisher_f_sf(x, df1, df2):
    from .distributions.complement import complement
    from .distributions.fisher_f import cdf_fisher_f_complement, fisher_f_distribution
    d = fisher_f_distribution().init(df1, df2)
    return cdf_fisher_f_complement(complement(d, x))
def boost_fisher_f_quantile(prob, df1, df2):
    from .distributions.fisher_f import fisher_f_distribution, quantile_fisher_f
    d = fisher_f_distribution().init(df1, df2)
    return quantile_fisher_f(d, prob)
def boost_fisher_f_isf(tail, df1, df2):
    from .distributions.complement import complement
    from .distributions.fisher_f import fisher_f_distribution, quantile_fisher_f_complement
    d = fisher_f_distribution().init(df1, df2)
    return quantile_fisher_f_complement(complement(d, tail))
def boost_hyperexponential(probabilities, rates, x):
    from .distributions.complement import complement
    from .distributions.hyperexponential import cdf_hyperexponential, cdf_hyperexponential_complement, hyperexponential_distribution, mean_hyperexponential, pdf_hyperexponential, variance_hyperexponential
    same(probabilities, rates)
    d = hyperexponential_distribution().init(probabilities, rates)
    return [pdf_hyperexponential(d, x), cdf_hyperexponential(d, x), cdf_hyperexponential_complement(complement(d, x)), mean_hyperexponential(d), variance_hyperexponential(d)]
def boost_fisher_f_hazard(x, df1, df2):
    from .distributions.detail.derived_accessors import hazard_fisher_f
    from .distributions.fisher_f import fisher_f_distribution
    d = fisher_f_distribution().init(df1, df2)
    return hazard_fisher_f(d, x)
def boost_fisher_f_chf(x, df1, df2):
    from .distributions.detail.derived_accessors import chf_fisher_f
    from .distributions.fisher_f import fisher_f_distribution
    d = fisher_f_distribution().init(df1, df2)
    return chf_fisher_f(d, x)
def boost_fisher_f_distribution(df1, df2, points):
    from .distributions.fisher_f import fisher_f_distribution
    d = fisher_f_distribution().init(df1, df2)
    return describe_fisher_f(d, points, False)
def boost_gamma_pdf(x, shape, scale):
    from .distributions.gamma import gamma_distribution, pdf_gamma
    d = gamma_distribution().init(shape, scale)
    return pdf_gamma(d, x)
def boost_gamma_logpdf(x, shape, scale):
    from .distributions.gamma import gamma_distribution, logpdf_gamma
    d = gamma_distribution().init(shape, scale)
    return logpdf_gamma(d, x)
def boost_gamma_cdf(x, shape, scale):
    from .distributions.gamma import cdf_gamma, gamma_distribution
    d = gamma_distribution().init(shape, scale)
    return cdf_gamma(d, x)
def boost_gamma_logcdf(x, shape, scale):
    from .distributions.gamma import gamma_distribution, logcdf_gamma
    d = gamma_distribution().init(shape, scale)
    return logcdf_gamma(d, x)
def boost_gamma_sf(x, shape, scale):
    from .distributions.complement import complement
    from .distributions.gamma import cdf_gamma_complement, gamma_distribution
    d = gamma_distribution().init(shape, scale)
    return cdf_gamma_complement(complement(d, x))
def boost_gamma_quantile(prob, shape, scale):
    from .distributions.gamma import gamma_distribution, quantile_gamma
    d = gamma_distribution().init(shape, scale)
    return quantile_gamma(d, prob)
def boost_gamma_isf(tail, shape, scale):
    from .distributions.complement import complement
    from .distributions.gamma import gamma_distribution, quantile_gamma_complement
    d = gamma_distribution().init(shape, scale)
    return quantile_gamma_complement(complement(d, tail))
def boost_gamma_hazard(x, shape, scale):
    from .distributions.detail.derived_accessors import hazard_gamma
    from .distributions.gamma import gamma_distribution
    d = gamma_distribution().init(shape, scale)
    return hazard_gamma(d, x)
def boost_gamma_chf(x, shape, scale):
    from .distributions.detail.derived_accessors import chf_gamma
    from .distributions.gamma import gamma_distribution
    d = gamma_distribution().init(shape, scale)
    return chf_gamma(d, x)
def boost_gamma_distribution(shape, scale, points):
    from .distributions.gamma import gamma_distribution
    d = gamma_distribution().init(shape, scale)
    return describe_gamma(d, points, False)
def boost_generalized_extreme_value_pdf(x, location, scale, shape):
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution, pdf_generalized_extreme_value
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return pdf_generalized_extreme_value(d, x)
def boost_generalized_extreme_value_logpdf(x, location, scale, shape):
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution, logpdf_generalized_extreme_value
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return logpdf_generalized_extreme_value(d, x)
def boost_generalized_extreme_value_cdf(x, location, scale, shape):
    from .distributions.generalized_extreme_value import cdf_generalized_extreme_value, generalized_extreme_value_distribution
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return cdf_generalized_extreme_value(d, x)
def boost_generalized_extreme_value_logcdf(x, location, scale, shape):
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution, logcdf_generalized_extreme_value
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return logcdf_generalized_extreme_value(d, x)
def boost_generalized_extreme_value_sf(x, location, scale, shape):
    from .distributions.complement import complement
    from .distributions.generalized_extreme_value import cdf_generalized_extreme_value_complement, generalized_extreme_value_distribution
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return cdf_generalized_extreme_value_complement(complement(d, x))
def boost_generalized_extreme_value_quantile(prob, location, scale, shape):
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution, quantile_generalized_extreme_value
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return quantile_generalized_extreme_value(d, prob)
def boost_generalized_extreme_value_isf(tail, location, scale, shape):
    from .distributions.complement import complement
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution, quantile_generalized_extreme_value_complement
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return quantile_generalized_extreme_value_complement(complement(d, tail))
def boost_generalized_extreme_value_hazard(x, location, scale, shape):
    from .distributions.detail.derived_accessors import hazard_generalized_extreme_value
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return hazard_generalized_extreme_value(d, x)
def boost_generalized_extreme_value_chf(x, location, scale, shape):
    from .distributions.detail.derived_accessors import chf_generalized_extreme_value
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return chf_generalized_extreme_value(d, x)
def boost_generalized_extreme_value_distribution(location, scale, shape, points):
    from .distributions.generalized_extreme_value import generalized_extreme_value_distribution
    d = generalized_extreme_value_distribution().init(location, scale, shape)
    return describe_generalized_extreme_value(d, points, False)
def boost_geometric_pdf(x, p):
    from .distributions.geometric import geometric_distribution, pdf_geometric
    d = geometric_distribution().init(p)
    return pdf_geometric(d, x)
def boost_geometric_logpdf(x, p):
    from .distributions.detail.derived_accessors import logpdf_geometric
    from .distributions.geometric import geometric_distribution
    d = geometric_distribution().init(p)
    return logpdf_geometric(d, x)
def boost_geometric_cdf(x, p):
    from .distributions.geometric import cdf_geometric, geometric_distribution
    d = geometric_distribution().init(p)
    return cdf_geometric(d, x)
def boost_geometric_logcdf(x, p):
    from .distributions.geometric import geometric_distribution, logcdf_geometric
    d = geometric_distribution().init(p)
    return logcdf_geometric(d, x)
def boost_geometric_sf(x, p):
    from .distributions.complement import complement
    from .distributions.geometric import cdf_geometric_complement, geometric_distribution
    d = geometric_distribution().init(p)
    return cdf_geometric_complement(complement(d, x))
def boost_geometric_quantile(prob, p):
    from .distributions.geometric import geometric_distribution, quantile_geometric
    d = geometric_distribution().init(p)
    return quantile_geometric(d, prob)
def boost_geometric_isf(tail, p):
    from .distributions.complement import complement
    from .distributions.geometric import geometric_distribution, quantile_geometric_complement
    d = geometric_distribution().init(p)
    return quantile_geometric_complement(complement(d, tail))
def boost_geometric_hazard(x, p):
    from .distributions.detail.derived_accessors import hazard_geometric
    from .distributions.geometric import geometric_distribution
    d = geometric_distribution().init(p)
    return hazard_geometric(d, x)
def boost_geometric_chf(x, p):
    from .distributions.detail.derived_accessors import chf_geometric
    from .distributions.geometric import geometric_distribution
    d = geometric_distribution().init(p)
    return chf_geometric(d, x)
def boost_geometric_distribution(p, points):
    from .distributions.geometric import geometric_distribution
    d = geometric_distribution().init(p)
    return describe_geometric(d, points, True)
def boost_holtsmark_pdf(x, location, scale):
    from .distributions.holtsmark import holtsmark_distribution, pdf_holtsmark
    d = holtsmark_distribution().init(location, scale)
    return pdf_holtsmark(d, x)
def boost_holtsmark_logpdf(x, location, scale):
    from .distributions.detail.derived_accessors import logpdf_holtsmark
    from .distributions.holtsmark import holtsmark_distribution
    d = holtsmark_distribution().init(location, scale)
    return logpdf_holtsmark(d, x)
def boost_holtsmark_cdf(x, location, scale):
    from .distributions.holtsmark import cdf_holtsmark, holtsmark_distribution
    d = holtsmark_distribution().init(location, scale)
    return cdf_holtsmark(d, x)
def boost_holtsmark_logcdf(x, location, scale):
    from .distributions.detail.derived_accessors import logcdf_holtsmark
    from .distributions.holtsmark import holtsmark_distribution
    d = holtsmark_distribution().init(location, scale)
    return logcdf_holtsmark(d, x)
def boost_holtsmark_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.holtsmark import cdf_holtsmark_complement, holtsmark_distribution
    d = holtsmark_distribution().init(location, scale)
    return cdf_holtsmark_complement(complement(d, x))
def boost_holtsmark_quantile(prob, location, scale):
    from .distributions.holtsmark import holtsmark_distribution, quantile_holtsmark
    d = holtsmark_distribution().init(location, scale)
    return quantile_holtsmark(d, prob)
def boost_holtsmark_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.holtsmark import holtsmark_distribution, quantile_holtsmark_complement
    d = holtsmark_distribution().init(location, scale)
    return quantile_holtsmark_complement(complement(d, tail))
def boost_holtsmark_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_holtsmark
    from .distributions.holtsmark import holtsmark_distribution
    d = holtsmark_distribution().init(location, scale)
    return hazard_holtsmark(d, x)
def boost_holtsmark_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_holtsmark
    from .distributions.holtsmark import holtsmark_distribution
    d = holtsmark_distribution().init(location, scale)
    return chf_holtsmark(d, x)
def boost_holtsmark_distribution(location, scale, points):
    from .distributions.holtsmark import holtsmark_distribution
    d = holtsmark_distribution().init(location, scale)
    return describe_holtsmark(d, points, False)
def boost_hyperexponential_pdf(x, p1, lambda1, p2, lambda2):
    from .distributions.hyperexponential import pdf_hyperexponential
    d = hyper(p1, lambda1, p2, lambda2)
    return pdf_hyperexponential(d, x)
def boost_hyperexponential_logpdf(x, p1, lambda1, p2, lambda2):
    from .distributions.detail.derived_accessors import logpdf_hyperexponential
    d = hyper(p1, lambda1, p2, lambda2)
    return logpdf_hyperexponential(d, x)
def boost_hyperexponential_cdf(x, p1, lambda1, p2, lambda2):
    from .distributions.hyperexponential import cdf_hyperexponential
    d = hyper(p1, lambda1, p2, lambda2)
    return cdf_hyperexponential(d, x)
def boost_hyperexponential_logcdf(x, p1, lambda1, p2, lambda2):
    from .distributions.detail.derived_accessors import logcdf_hyperexponential
    d = hyper(p1, lambda1, p2, lambda2)
    return logcdf_hyperexponential(d, x)
def boost_hyperexponential_sf(x, p1, lambda1, p2, lambda2):
    from .distributions.complement import complement
    from .distributions.hyperexponential import cdf_hyperexponential_complement
    d = hyper(p1, lambda1, p2, lambda2)
    return cdf_hyperexponential_complement(complement(d, x))
def boost_hyperexponential_quantile(prob, p1, lambda1, p2, lambda2):
    from .distributions.hyperexponential import quantile_hyperexponential
    d = hyper(p1, lambda1, p2, lambda2)
    return quantile_hyperexponential(d, prob)
def boost_hyperexponential_isf(tail, p1, lambda1, p2, lambda2):
    from .distributions.complement import complement
    from .distributions.hyperexponential import quantile_hyperexponential_complement
    d = hyper(p1, lambda1, p2, lambda2)
    return quantile_hyperexponential_complement(complement(d, tail))
def boost_hyperexponential_hazard(x, p1, lambda1, p2, lambda2):
    from .distributions.detail.derived_accessors import hazard_hyperexponential
    d = hyper(p1, lambda1, p2, lambda2)
    return hazard_hyperexponential(d, x)
def boost_hyperexponential_chf(x, p1, lambda1, p2, lambda2):
    from .distributions.detail.derived_accessors import chf_hyperexponential
    d = hyper(p1, lambda1, p2, lambda2)
    return chf_hyperexponential(d, x)
def boost_hyperexponential_distribution(p1, lambda1, p2, lambda2, points):
    d = hyper(p1, lambda1, p2, lambda2)
    return describe_hyperexponential(d, points, False)
def boost_hypergeometric_pdf(x, r, n, N):
    from .distributions.hypergeometric import hypergeometric_distribution, pdf_hypergeometric_2
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return pdf_hypergeometric_2(d, x)
def boost_hypergeometric_logpdf(x, r, n, N):
    from .distributions.detail.derived_accessors import logpdf_hypergeometric
    from .distributions.hypergeometric import hypergeometric_distribution
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return logpdf_hypergeometric(d, x)
def boost_hypergeometric_cdf(x, r, n, N):
    from .distributions.hypergeometric import cdf_hypergeometric_2, hypergeometric_distribution
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return cdf_hypergeometric_2(d, x)
def boost_hypergeometric_logcdf(x, r, n, N):
    from .distributions.detail.derived_accessors import logcdf_hypergeometric
    from .distributions.hypergeometric import hypergeometric_distribution
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return logcdf_hypergeometric(d, x)
def boost_hypergeometric_sf(x, r, n, N):
    from .distributions.complement import complement
    from .distributions.hypergeometric import cdf_hypergeometric_complement_2, hypergeometric_distribution
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return cdf_hypergeometric_complement_2(complement(d, x))
def boost_hypergeometric_quantile(prob, r, n, N):
    from .distributions.hypergeometric import hypergeometric_distribution, quantile_hypergeometric
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return quantile_hypergeometric(d, prob)
def boost_hypergeometric_isf(tail, r, n, N):
    from .distributions.complement import complement
    from .distributions.hypergeometric import hypergeometric_distribution, quantile_hypergeometric_complement
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return quantile_hypergeometric_complement(complement(d, tail))
def boost_hypergeometric_hazard(x, r, n, N):
    from .distributions.detail.derived_accessors import hazard_hypergeometric
    from .distributions.hypergeometric import hypergeometric_distribution
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return hazard_hypergeometric(d, x)
def boost_hypergeometric_chf(x, r, n, N):
    from .distributions.detail.derived_accessors import chf_hypergeometric
    from .distributions.hypergeometric import hypergeometric_distribution
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return chf_hypergeometric(d, x)
def boost_hypergeometric_distribution(r, n, N, points):
    from .distributions.hypergeometric import hypergeometric_distribution
    d = hypergeometric_distribution().init(cnt(r), cnt(n), cnt(N))
    return describe_hypergeometric(d, points, True)
def boost_inverse_chi_squared_pdf(x, df, scale):
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution, pdf_inverse_chi_squared
    d = inverse_chi_squared_distribution().init(df, scale)
    return pdf_inverse_chi_squared(d, x)
def boost_inverse_chi_squared_logpdf(x, df, scale):
    from .distributions.detail.derived_accessors import logpdf_inverse_chi_squared
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution
    d = inverse_chi_squared_distribution().init(df, scale)
    return logpdf_inverse_chi_squared(d, x)
def boost_inverse_chi_squared_cdf(x, df, scale):
    from .distributions.inverse_chi_squared import cdf_inverse_chi_squared, inverse_chi_squared_distribution
    d = inverse_chi_squared_distribution().init(df, scale)
    return cdf_inverse_chi_squared(d, x)
def boost_inverse_chi_squared_logcdf(x, df, scale):
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution, logcdf_inverse_chi_squared
    d = inverse_chi_squared_distribution().init(df, scale)
    return logcdf_inverse_chi_squared(d, x)
def boost_inverse_chi_squared_sf(x, df, scale):
    from .distributions.complement import complement
    from .distributions.inverse_chi_squared import cdf_inverse_chi_squared_complement, inverse_chi_squared_distribution
    d = inverse_chi_squared_distribution().init(df, scale)
    return cdf_inverse_chi_squared_complement(complement(d, x))
def boost_inverse_chi_squared_quantile(prob, df, scale):
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution, quantile_inverse_chi_squared
    d = inverse_chi_squared_distribution().init(df, scale)
    return quantile_inverse_chi_squared(d, prob)
def boost_inverse_chi_squared_isf(tail, df, scale):
    from .distributions.complement import complement
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution, quantile_inverse_chi_squared_complement
    d = inverse_chi_squared_distribution().init(df, scale)
    return quantile_inverse_chi_squared_complement(complement(d, tail))
def boost_inverse_chi_squared_hazard(x, df, scale):
    from .distributions.detail.derived_accessors import hazard_inverse_chi_squared
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution
    d = inverse_chi_squared_distribution().init(df, scale)
    return hazard_inverse_chi_squared(d, x)
def boost_inverse_chi_squared_chf(x, df, scale):
    from .distributions.detail.derived_accessors import chf_inverse_chi_squared
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution
    d = inverse_chi_squared_distribution().init(df, scale)
    return chf_inverse_chi_squared(d, x)
def boost_inverse_chi_squared_distribution(df, scale, points):
    from .distributions.inverse_chi_squared import inverse_chi_squared_distribution
    d = inverse_chi_squared_distribution().init(df, scale)
    return describe_inverse_chi_squared(d, points, False)
def boost_inverse_gamma_pdf(x, shape, scale):
    from .distributions.inverse_gamma import inverse_gamma_distribution, pdf_inverse_gamma
    d = inverse_gamma_distribution().init(shape, scale)
    return pdf_inverse_gamma(d, x)
def boost_inverse_gamma_logpdf(x, shape, scale):
    from .distributions.inverse_gamma import inverse_gamma_distribution, logpdf_inverse_gamma
    d = inverse_gamma_distribution().init(shape, scale)
    return logpdf_inverse_gamma(d, x)
def boost_inverse_gamma_cdf(x, shape, scale):
    from .distributions.inverse_gamma import cdf_inverse_gamma, inverse_gamma_distribution
    d = inverse_gamma_distribution().init(shape, scale)
    return cdf_inverse_gamma(d, x)
def boost_inverse_gamma_logcdf(x, shape, scale):
    from .distributions.inverse_gamma import inverse_gamma_distribution, logcdf_inverse_gamma
    d = inverse_gamma_distribution().init(shape, scale)
    return logcdf_inverse_gamma(d, x)
def boost_inverse_gamma_sf(x, shape, scale):
    from .distributions.complement import complement
    from .distributions.inverse_gamma import cdf_inverse_gamma_complement, inverse_gamma_distribution
    d = inverse_gamma_distribution().init(shape, scale)
    return cdf_inverse_gamma_complement(complement(d, x))
def boost_inverse_gamma_quantile(prob, shape, scale):
    from .distributions.inverse_gamma import inverse_gamma_distribution, quantile_inverse_gamma
    d = inverse_gamma_distribution().init(shape, scale)
    return quantile_inverse_gamma(d, prob)
def boost_inverse_gamma_isf(tail, shape, scale):
    from .distributions.complement import complement
    from .distributions.inverse_gamma import inverse_gamma_distribution, quantile_inverse_gamma_complement
    d = inverse_gamma_distribution().init(shape, scale)
    return quantile_inverse_gamma_complement(complement(d, tail))
def boost_inverse_gamma_hazard(x, shape, scale):
    from .distributions.detail.derived_accessors import hazard_inverse_gamma
    from .distributions.inverse_gamma import inverse_gamma_distribution
    d = inverse_gamma_distribution().init(shape, scale)
    return hazard_inverse_gamma(d, x)
def boost_inverse_gamma_chf(x, shape, scale):
    from .distributions.detail.derived_accessors import chf_inverse_gamma
    from .distributions.inverse_gamma import inverse_gamma_distribution
    d = inverse_gamma_distribution().init(shape, scale)
    return chf_inverse_gamma(d, x)
def boost_inverse_gamma_distribution(shape, scale, points):
    from .distributions.inverse_gamma import inverse_gamma_distribution
    d = inverse_gamma_distribution().init(shape, scale)
    return describe_inverse_gamma(d, points, False)
def boost_inverse_gaussian_pdf(x, mean, scale):
    from .distributions.inverse_gaussian import inverse_gaussian_distribution, pdf_inverse_gaussian
    d = inverse_gaussian_distribution().init(mean, scale)
    return pdf_inverse_gaussian(d, x)
def boost_inverse_gaussian_logpdf(x, mean, scale):
    from .distributions.inverse_gaussian import inverse_gaussian_distribution, logpdf_inverse_gaussian
    d = inverse_gaussian_distribution().init(mean, scale)
    return logpdf_inverse_gaussian(d, x)
def boost_inverse_gaussian_cdf(x, mean, scale):
    from .distributions.inverse_gaussian import cdf_inverse_gaussian, inverse_gaussian_distribution
    d = inverse_gaussian_distribution().init(mean, scale)
    return cdf_inverse_gaussian(d, x)
def boost_inverse_gaussian_logcdf(x, mean, scale):
    from .distributions.detail.derived_accessors import logcdf_inverse_gaussian
    from .distributions.inverse_gaussian import inverse_gaussian_distribution
    d = inverse_gaussian_distribution().init(mean, scale)
    return logcdf_inverse_gaussian(d, x)
def boost_inverse_gaussian_sf(x, mean, scale):
    from .distributions.complement import complement
    from .distributions.inverse_gaussian import cdf_inverse_gaussian_complement, inverse_gaussian_distribution
    d = inverse_gaussian_distribution().init(mean, scale)
    return cdf_inverse_gaussian_complement(complement(d, x))
def boost_inverse_gaussian_quantile(prob, mean, scale):
    from .distributions.inverse_gaussian import inverse_gaussian_distribution, quantile_inverse_gaussian
    d = inverse_gaussian_distribution().init(mean, scale)
    return quantile_inverse_gaussian(d, prob)
def boost_inverse_gaussian_isf(tail, mean, scale):
    from .distributions.complement import complement
    from .distributions.inverse_gaussian import inverse_gaussian_distribution, quantile_inverse_gaussian_complement
    d = inverse_gaussian_distribution().init(mean, scale)
    return quantile_inverse_gaussian_complement(complement(d, tail))
def boost_inverse_gaussian_hazard(x, mean, scale):
    from .distributions.detail.derived_accessors import hazard_inverse_gaussian
    from .distributions.inverse_gaussian import inverse_gaussian_distribution
    d = inverse_gaussian_distribution().init(mean, scale)
    return hazard_inverse_gaussian(d, x)
def boost_inverse_gaussian_chf(x, mean, scale):
    from .distributions.detail.derived_accessors import chf_inverse_gaussian
    from .distributions.inverse_gaussian import inverse_gaussian_distribution
    d = inverse_gaussian_distribution().init(mean, scale)
    return chf_inverse_gaussian(d, x)
def boost_inverse_gaussian_distribution(mean, scale, points):
    from .distributions.inverse_gaussian import inverse_gaussian_distribution
    d = inverse_gaussian_distribution().init(mean, scale)
    return describe_inverse_gaussian(d, points, False)
def boost_kolmogorov_smirnov_pdf(x, n):
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution, pdf_kolmogorov_smirnov
    d = kolmogorov_smirnov_distribution().init(n)
    return pdf_kolmogorov_smirnov(d, x)
def boost_kolmogorov_smirnov_logpdf(x, n):
    from .distributions.detail.derived_accessors import logpdf_kolmogorov_smirnov
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution
    d = kolmogorov_smirnov_distribution().init(n)
    return logpdf_kolmogorov_smirnov(d, x)
def boost_kolmogorov_smirnov_cdf(x, n):
    from .distributions.kolmogorov_smirnov import cdf_kolmogorov_smirnov, kolmogorov_smirnov_distribution
    d = kolmogorov_smirnov_distribution().init(n)
    return cdf_kolmogorov_smirnov(d, x)
def boost_kolmogorov_smirnov_logcdf(x, n):
    from .distributions.detail.derived_accessors import logcdf_kolmogorov_smirnov
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution
    d = kolmogorov_smirnov_distribution().init(n)
    return logcdf_kolmogorov_smirnov(d, x)
def boost_kolmogorov_smirnov_sf(x, n):
    from .distributions.complement import complement
    from .distributions.kolmogorov_smirnov import cdf_kolmogorov_smirnov_complement, kolmogorov_smirnov_distribution
    d = kolmogorov_smirnov_distribution().init(n)
    return cdf_kolmogorov_smirnov_complement(complement(d, x))
def boost_kolmogorov_smirnov_quantile(prob, n):
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution, quantile_kolmogorov_smirnov
    d = kolmogorov_smirnov_distribution().init(n)
    return quantile_kolmogorov_smirnov(d, prob)
def boost_kolmogorov_smirnov_isf(tail, n):
    from .distributions.complement import complement
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution, quantile_kolmogorov_smirnov_complement
    d = kolmogorov_smirnov_distribution().init(n)
    return quantile_kolmogorov_smirnov_complement(complement(d, tail))
def boost_kolmogorov_smirnov_hazard(x, n):
    from .distributions.detail.derived_accessors import hazard_kolmogorov_smirnov
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution
    d = kolmogorov_smirnov_distribution().init(n)
    return hazard_kolmogorov_smirnov(d, x)
def boost_kolmogorov_smirnov_chf(x, n):
    from .distributions.detail.derived_accessors import chf_kolmogorov_smirnov
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution
    d = kolmogorov_smirnov_distribution().init(n)
    return chf_kolmogorov_smirnov(d, x)
def boost_kolmogorov_smirnov_distribution(n, points):
    from .distributions.kolmogorov_smirnov import kolmogorov_smirnov_distribution
    d = kolmogorov_smirnov_distribution().init(n)
    return describe_kolmogorov_smirnov(d, points, False)
def boost_landau_pdf(x, location, scale):
    from .distributions.landau import landau_distribution, pdf_landau
    d = landau_distribution().init(location, scale)
    return pdf_landau(d, x)
def boost_landau_logpdf(x, location, scale):
    from .distributions.detail.derived_accessors import logpdf_landau
    from .distributions.landau import landau_distribution
    d = landau_distribution().init(location, scale)
    return logpdf_landau(d, x)
def boost_landau_cdf(x, location, scale):
    from .distributions.landau import cdf_landau, landau_distribution
    d = landau_distribution().init(location, scale)
    return cdf_landau(d, x)
def boost_landau_logcdf(x, location, scale):
    from .distributions.detail.derived_accessors import logcdf_landau
    from .distributions.landau import landau_distribution
    d = landau_distribution().init(location, scale)
    return logcdf_landau(d, x)
def boost_landau_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.landau import cdf_landau_complement, landau_distribution
    d = landau_distribution().init(location, scale)
    return cdf_landau_complement(complement(d, x))
def boost_landau_quantile(prob, location, scale):
    from .distributions.landau import landau_distribution, quantile_landau
    d = landau_distribution().init(location, scale)
    return quantile_landau(d, prob)
def boost_landau_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.landau import landau_distribution, quantile_landau_complement
    d = landau_distribution().init(location, scale)
    return quantile_landau_complement(complement(d, tail))
def boost_landau_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_landau
    from .distributions.landau import landau_distribution
    d = landau_distribution().init(location, scale)
    return hazard_landau(d, x)
def boost_landau_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_landau
    from .distributions.landau import landau_distribution
    d = landau_distribution().init(location, scale)
    return chf_landau(d, x)
def boost_landau_distribution(location, scale, points):
    from .distributions.landau import landau_distribution
    d = landau_distribution().init(location, scale)
    return describe_landau(d, points, False)
def boost_laplace_pdf(x, location, scale):
    from .distributions.laplace import laplace_distribution, pdf_laplace
    d = laplace_distribution().init(location, scale)
    return pdf_laplace(d, x)
def boost_laplace_logpdf(x, location, scale):
    from .distributions.laplace import laplace_distribution, logpdf_laplace
    d = laplace_distribution().init(location, scale)
    return logpdf_laplace(d, x)
def boost_laplace_cdf(x, location, scale):
    from .distributions.laplace import cdf_laplace, laplace_distribution
    d = laplace_distribution().init(location, scale)
    return cdf_laplace(d, x)
def boost_laplace_logcdf(x, location, scale):
    from .distributions.laplace import laplace_distribution, logcdf_laplace
    d = laplace_distribution().init(location, scale)
    return logcdf_laplace(d, x)
def boost_laplace_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.laplace import cdf_laplace_complement, laplace_distribution
    d = laplace_distribution().init(location, scale)
    return cdf_laplace_complement(complement(d, x))
def boost_laplace_quantile(prob, location, scale):
    from .distributions.laplace import laplace_distribution, quantile_laplace
    d = laplace_distribution().init(location, scale)
    return quantile_laplace(d, prob)
def boost_laplace_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.laplace import laplace_distribution, quantile_laplace_complement
    d = laplace_distribution().init(location, scale)
    return quantile_laplace_complement(complement(d, tail))
def boost_laplace_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_laplace
    from .distributions.laplace import laplace_distribution
    d = laplace_distribution().init(location, scale)
    return hazard_laplace(d, x)
def boost_laplace_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_laplace
    from .distributions.laplace import laplace_distribution
    d = laplace_distribution().init(location, scale)
    return chf_laplace(d, x)
def boost_laplace_distribution(location, scale, points):
    from .distributions.laplace import laplace_distribution
    d = laplace_distribution().init(location, scale)
    return describe_laplace(d, points, False)
def boost_logistic_pdf(x, location, scale):
    from .distributions.logistic import logistic_distribution, pdf_logistic
    d = logistic_distribution().init(location, scale)
    return pdf_logistic(d, x)
def boost_logistic_logpdf(x, location, scale):
    from .distributions.detail.derived_accessors import logpdf_logistic
    from .distributions.logistic import logistic_distribution
    d = logistic_distribution().init(location, scale)
    return logpdf_logistic(d, x)
def boost_logistic_cdf(x, location, scale):
    from .distributions.logistic import cdf_logistic, logistic_distribution
    d = logistic_distribution().init(location, scale)
    return cdf_logistic(d, x)
def boost_logistic_logcdf(x, location, scale):
    from .distributions.logistic import logcdf_logistic, logistic_distribution
    d = logistic_distribution().init(location, scale)
    return logcdf_logistic(d, x)
def boost_logistic_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.logistic import cdf_logistic_complement, logistic_distribution
    d = logistic_distribution().init(location, scale)
    return cdf_logistic_complement(complement(d, x))
def boost_logistic_quantile(prob, location, scale):
    from .distributions.logistic import logistic_distribution, quantile_logistic
    d = logistic_distribution().init(location, scale)
    return quantile_logistic(d, prob)
def boost_logistic_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.logistic import logistic_distribution, quantile_logistic_complement
    d = logistic_distribution().init(location, scale)
    return quantile_logistic_complement(complement(d, tail))
def boost_logistic_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_logistic
    from .distributions.logistic import logistic_distribution
    d = logistic_distribution().init(location, scale)
    return hazard_logistic(d, x)
def boost_logistic_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_logistic
    from .distributions.logistic import logistic_distribution
    d = logistic_distribution().init(location, scale)
    return chf_logistic(d, x)
def boost_logistic_distribution(location, scale, points):
    from .distributions.logistic import logistic_distribution
    d = logistic_distribution().init(location, scale)
    return describe_logistic(d, points, False)
def boost_lognormal_pdf(x, location, scale):
    from .distributions.lognormal import lognormal_distribution, pdf_lognormal
    d = lognormal_distribution().init(location, scale)
    return pdf_lognormal(d, x)
def boost_lognormal_logpdf(x, location, scale):
    from .distributions.detail.derived_accessors import logpdf_lognormal
    from .distributions.lognormal import lognormal_distribution
    d = lognormal_distribution().init(location, scale)
    return logpdf_lognormal(d, x)
def boost_lognormal_cdf(x, location, scale):
    from .distributions.lognormal import cdf_lognormal, lognormal_distribution
    d = lognormal_distribution().init(location, scale)
    return cdf_lognormal(d, x)
def boost_lognormal_logcdf(x, location, scale):
    from .distributions.detail.derived_accessors import logcdf_lognormal
    from .distributions.lognormal import lognormal_distribution
    d = lognormal_distribution().init(location, scale)
    return logcdf_lognormal(d, x)
def boost_lognormal_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.lognormal import cdf_lognormal_complement, lognormal_distribution
    d = lognormal_distribution().init(location, scale)
    return cdf_lognormal_complement(complement(d, x))
def boost_lognormal_quantile(prob, location, scale):
    from .distributions.lognormal import lognormal_distribution, quantile_lognormal
    d = lognormal_distribution().init(location, scale)
    return quantile_lognormal(d, prob)
def boost_lognormal_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.lognormal import lognormal_distribution, quantile_lognormal_complement
    d = lognormal_distribution().init(location, scale)
    return quantile_lognormal_complement(complement(d, tail))
def boost_lognormal_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_lognormal
    from .distributions.lognormal import lognormal_distribution
    d = lognormal_distribution().init(location, scale)
    return hazard_lognormal(d, x)
def boost_lognormal_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_lognormal
    from .distributions.lognormal import lognormal_distribution
    d = lognormal_distribution().init(location, scale)
    return chf_lognormal(d, x)
def boost_lognormal_distribution(location, scale, points):
    from .distributions.lognormal import lognormal_distribution
    d = lognormal_distribution().init(location, scale)
    return describe_lognormal(d, points, False)
def boost_mapairy_pdf(x, location, scale):
    from .distributions.mapairy import mapairy_distribution, pdf_mapairy
    d = mapairy_distribution().init(location, scale)
    return pdf_mapairy(d, x)
def boost_mapairy_logpdf(x, location, scale):
    from .distributions.detail.derived_accessors import logpdf_mapairy
    from .distributions.mapairy import mapairy_distribution
    d = mapairy_distribution().init(location, scale)
    return logpdf_mapairy(d, x)
def boost_mapairy_cdf(x, location, scale):
    from .distributions.mapairy import cdf_mapairy, mapairy_distribution
    d = mapairy_distribution().init(location, scale)
    return cdf_mapairy(d, x)
def boost_mapairy_logcdf(x, location, scale):
    from .distributions.detail.derived_accessors import logcdf_mapairy
    from .distributions.mapairy import mapairy_distribution
    d = mapairy_distribution().init(location, scale)
    return logcdf_mapairy(d, x)
def boost_mapairy_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.mapairy import cdf_mapairy_complement, mapairy_distribution
    d = mapairy_distribution().init(location, scale)
    return cdf_mapairy_complement(complement(d, x))
def boost_mapairy_quantile(prob, location, scale):
    from .distributions.mapairy import mapairy_distribution, quantile_mapairy
    d = mapairy_distribution().init(location, scale)
    return quantile_mapairy(d, prob)
def boost_mapairy_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.mapairy import mapairy_distribution, quantile_mapairy_complement
    d = mapairy_distribution().init(location, scale)
    return quantile_mapairy_complement(complement(d, tail))
def boost_mapairy_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_mapairy
    from .distributions.mapairy import mapairy_distribution
    d = mapairy_distribution().init(location, scale)
    return hazard_mapairy(d, x)
def boost_mapairy_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_mapairy
    from .distributions.mapairy import mapairy_distribution
    d = mapairy_distribution().init(location, scale)
    return chf_mapairy(d, x)
def boost_mapairy_distribution(location, scale, points):
    from .distributions.mapairy import mapairy_distribution
    d = mapairy_distribution().init(location, scale)
    return describe_mapairy(d, points, False)
def boost_negative_binomial_pdf(x, r, p):
    from .distributions.negative_binomial import negative_binomial_distribution, pdf_negative_binomial
    d = negative_binomial_distribution().init(r, p)
    return pdf_negative_binomial(d, x)
def boost_negative_binomial_logpdf(x, r, p):
    from .distributions.detail.derived_accessors import logpdf_negative_binomial
    from .distributions.negative_binomial import negative_binomial_distribution
    d = negative_binomial_distribution().init(r, p)
    return logpdf_negative_binomial(d, x)
def boost_negative_binomial_cdf(x, r, p):
    from .distributions.negative_binomial import cdf_negative_binomial, negative_binomial_distribution
    d = negative_binomial_distribution().init(r, p)
    return cdf_negative_binomial(d, x)
def boost_negative_binomial_logcdf(x, r, p):
    from .distributions.negative_binomial import logcdf_negative_binomial, negative_binomial_distribution
    d = negative_binomial_distribution().init(r, p)
    return logcdf_negative_binomial(d, x)
def boost_negative_binomial_sf(x, r, p):
    from .distributions.complement import complement
    from .distributions.negative_binomial import cdf_negative_binomial_complement, negative_binomial_distribution
    d = negative_binomial_distribution().init(r, p)
    return cdf_negative_binomial_complement(complement(d, x))
def boost_negative_binomial_quantile(prob, r, p):
    from .distributions.negative_binomial import negative_binomial_distribution, quantile_negative_binomial
    d = negative_binomial_distribution().init(r, p)
    return quantile_negative_binomial(d, prob)
def boost_negative_binomial_isf(tail, r, p):
    from .distributions.complement import complement
    from .distributions.negative_binomial import negative_binomial_distribution, quantile_negative_binomial_complement
    d = negative_binomial_distribution().init(r, p)
    return quantile_negative_binomial_complement(complement(d, tail))
def boost_negative_binomial_hazard(x, r, p):
    from .distributions.detail.derived_accessors import hazard_negative_binomial
    from .distributions.negative_binomial import negative_binomial_distribution
    d = negative_binomial_distribution().init(r, p)
    return hazard_negative_binomial(d, x)
def boost_negative_binomial_chf(x, r, p):
    from .distributions.detail.derived_accessors import chf_negative_binomial
    from .distributions.negative_binomial import negative_binomial_distribution
    d = negative_binomial_distribution().init(r, p)
    return chf_negative_binomial(d, x)
def boost_negative_binomial_distribution(r, p, points):
    from .distributions.negative_binomial import negative_binomial_distribution
    d = negative_binomial_distribution().init(r, p)
    return describe_negative_binomial(d, points, True)
def boost_non_central_beta_pdf(x, alpha, beta, lambda_):
    from .distributions.non_central_beta import non_central_beta_distribution, pdf_non_central_beta
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return pdf_non_central_beta(d, x)
def boost_non_central_beta_logpdf(x, alpha, beta, lambda_):
    from .distributions.detail.derived_accessors import logpdf_non_central_beta
    from .distributions.non_central_beta import non_central_beta_distribution
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return logpdf_non_central_beta(d, x)
def boost_non_central_beta_cdf(x, alpha, beta, lambda_):
    from .distributions.non_central_beta import cdf_non_central_beta, non_central_beta_distribution
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return cdf_non_central_beta(d, x)
def boost_non_central_beta_logcdf(x, alpha, beta, lambda_):
    from .distributions.detail.derived_accessors import logcdf_non_central_beta
    from .distributions.non_central_beta import non_central_beta_distribution
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return logcdf_non_central_beta(d, x)
def boost_non_central_beta_sf(x, alpha, beta, lambda_):
    from .distributions.complement import complement
    from .distributions.non_central_beta import cdf_non_central_beta_complement, non_central_beta_distribution
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return cdf_non_central_beta_complement(complement(d, x))
def boost_non_central_beta_quantile(prob, alpha, beta, lambda_):
    from .distributions.non_central_beta import non_central_beta_distribution, quantile_non_central_beta
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return quantile_non_central_beta(d, prob)
def boost_non_central_beta_isf(tail, alpha, beta, lambda_):
    from .distributions.complement import complement
    from .distributions.non_central_beta import non_central_beta_distribution, quantile_non_central_beta_complement
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return quantile_non_central_beta_complement(complement(d, tail))
def boost_non_central_beta_hazard(x, alpha, beta, lambda_):
    from .distributions.detail.derived_accessors import hazard_non_central_beta
    from .distributions.non_central_beta import non_central_beta_distribution
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return hazard_non_central_beta(d, x)
def boost_non_central_beta_chf(x, alpha, beta, lambda_):
    from .distributions.detail.derived_accessors import chf_non_central_beta
    from .distributions.non_central_beta import non_central_beta_distribution
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return chf_non_central_beta(d, x)
def boost_non_central_beta_distribution(alpha, beta, lambda_, points):
    from .distributions.non_central_beta import non_central_beta_distribution
    d = non_central_beta_distribution().init(alpha, beta, lambda_)
    return describe_non_central_beta(d, points, False)
def boost_non_central_chi_squared_pdf(x, df, lambda_):
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution, pdf_non_central_chi_squared
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return pdf_non_central_chi_squared(d, x)
def boost_non_central_chi_squared_logpdf(x, df, lambda_):
    from .distributions.detail.derived_accessors import logpdf_non_central_chi_squared
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return logpdf_non_central_chi_squared(d, x)
def boost_non_central_chi_squared_cdf(x, df, lambda_):
    from .distributions.non_central_chi_squared import cdf_non_central_chi_squared, non_central_chi_squared_distribution
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return cdf_non_central_chi_squared(d, x)
def boost_non_central_chi_squared_logcdf(x, df, lambda_):
    from .distributions.detail.derived_accessors import logcdf_non_central_chi_squared
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return logcdf_non_central_chi_squared(d, x)
def boost_non_central_chi_squared_sf(x, df, lambda_):
    from .distributions.complement import complement
    from .distributions.non_central_chi_squared import cdf_non_central_chi_squared_complement, non_central_chi_squared_distribution
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return cdf_non_central_chi_squared_complement(complement(d, x))
def boost_non_central_chi_squared_quantile(prob, df, lambda_):
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution, quantile_non_central_chi_squared
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return quantile_non_central_chi_squared(d, prob)
def boost_non_central_chi_squared_isf(tail, df, lambda_):
    from .distributions.complement import complement
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution, quantile_non_central_chi_squared_complement
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return quantile_non_central_chi_squared_complement(complement(d, tail))
def boost_non_central_chi_squared_hazard(x, df, lambda_):
    from .distributions.detail.derived_accessors import hazard_non_central_chi_squared
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return hazard_non_central_chi_squared(d, x)
def boost_non_central_chi_squared_chf(x, df, lambda_):
    from .distributions.detail.derived_accessors import chf_non_central_chi_squared
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return chf_non_central_chi_squared(d, x)
def boost_non_central_chi_squared_distribution(df, lambda_, points):
    from .distributions.non_central_chi_squared import non_central_chi_squared_distribution
    d = non_central_chi_squared_distribution().init(df, lambda_)
    return describe_non_central_chi_squared(d, points, False)
def boost_non_central_f_pdf(x, df1, df2, lambda_):
    from .distributions.non_central_f import non_central_f_distribution, pdf_non_central_f
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return pdf_non_central_f(d, x)
def boost_non_central_f_logpdf(x, df1, df2, lambda_):
    from .distributions.detail.derived_accessors import logpdf_non_central_f
    from .distributions.non_central_f import non_central_f_distribution
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return logpdf_non_central_f(d, x)
def boost_non_central_f_cdf(x, df1, df2, lambda_):
    from .distributions.non_central_f import cdf_non_central_f, non_central_f_distribution
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return cdf_non_central_f(d, x)
def boost_non_central_f_logcdf(x, df1, df2, lambda_):
    from .distributions.detail.derived_accessors import logcdf_non_central_f
    from .distributions.non_central_f import non_central_f_distribution
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return logcdf_non_central_f(d, x)
def boost_non_central_f_sf(x, df1, df2, lambda_):
    from .distributions.complement import complement
    from .distributions.non_central_f import cdf_non_central_f_complement, non_central_f_distribution
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return cdf_non_central_f_complement(complement(d, x))
def boost_non_central_f_quantile(prob, df1, df2, lambda_):
    from .distributions.non_central_f import non_central_f_distribution, quantile_non_central_f
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return quantile_non_central_f(d, prob)
def boost_non_central_f_isf(tail, df1, df2, lambda_):
    from .distributions.complement import complement
    from .distributions.non_central_f import non_central_f_distribution, quantile_non_central_f_complement
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return quantile_non_central_f_complement(complement(d, tail))
def boost_non_central_f_hazard(x, df1, df2, lambda_):
    from .distributions.detail.derived_accessors import hazard_non_central_f
    from .distributions.non_central_f import non_central_f_distribution
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return hazard_non_central_f(d, x)
def boost_non_central_f_chf(x, df1, df2, lambda_):
    from .distributions.detail.derived_accessors import chf_non_central_f
    from .distributions.non_central_f import non_central_f_distribution
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return chf_non_central_f(d, x)
def boost_non_central_f_distribution(df1, df2, lambda_, points):
    from .distributions.non_central_f import non_central_f_distribution
    d = non_central_f_distribution().init(df1, df2, lambda_)
    return describe_non_central_f(d, points, False)
def boost_non_central_t_pdf(x, df, delta):
    from .distributions.non_central_t import non_central_t_distribution, pdf_non_central_t
    d = non_central_t_distribution().init(df, delta)
    return pdf_non_central_t(d, x)
def boost_non_central_t_logpdf(x, df, delta):
    from .distributions.detail.derived_accessors import logpdf_non_central_t
    from .distributions.non_central_t import non_central_t_distribution
    d = non_central_t_distribution().init(df, delta)
    return logpdf_non_central_t(d, x)
def boost_non_central_t_cdf(x, df, delta):
    from .distributions.non_central_t import cdf_non_central_t, non_central_t_distribution
    d = non_central_t_distribution().init(df, delta)
    return cdf_non_central_t(d, x)
def boost_non_central_t_logcdf(x, df, delta):
    from .distributions.detail.derived_accessors import logcdf_non_central_t
    from .distributions.non_central_t import non_central_t_distribution
    d = non_central_t_distribution().init(df, delta)
    return logcdf_non_central_t(d, x)
def boost_non_central_t_sf(x, df, delta):
    from .distributions.complement import complement
    from .distributions.non_central_t import cdf_non_central_t_complement, non_central_t_distribution
    d = non_central_t_distribution().init(df, delta)
    return cdf_non_central_t_complement(complement(d, x))
def boost_non_central_t_quantile(prob, df, delta):
    from .distributions.non_central_t import non_central_t_distribution, quantile_non_central_t
    d = non_central_t_distribution().init(df, delta)
    return quantile_non_central_t(d, prob)
def boost_non_central_t_isf(tail, df, delta):
    from .distributions.complement import complement
    from .distributions.non_central_t import non_central_t_distribution, quantile_non_central_t_complement
    d = non_central_t_distribution().init(df, delta)
    return quantile_non_central_t_complement(complement(d, tail))
def boost_non_central_t_hazard(x, df, delta):
    from .distributions.detail.derived_accessors import hazard_non_central_t
    from .distributions.non_central_t import non_central_t_distribution
    d = non_central_t_distribution().init(df, delta)
    return hazard_non_central_t(d, x)
def boost_non_central_t_chf(x, df, delta):
    from .distributions.detail.derived_accessors import chf_non_central_t
    from .distributions.non_central_t import non_central_t_distribution
    d = non_central_t_distribution().init(df, delta)
    return chf_non_central_t(d, x)
def boost_non_central_t_distribution(df, delta, points):
    from .distributions.non_central_t import non_central_t_distribution
    d = non_central_t_distribution().init(df, delta)
    return describe_non_central_t(d, points, False)
def boost_normal_pdf(x, mean, sd):
    from .distributions.normal import normal_distribution, pdf_normal
    d = normal_distribution().init(mean, sd)
    return pdf_normal(d, x)
def boost_normal_logpdf(x, mean, sd):
    from .distributions.normal import logpdf_normal, normal_distribution
    d = normal_distribution().init(mean, sd)
    return logpdf_normal(d, x)
def boost_normal_cdf(x, mean, sd):
    from .distributions.normal import cdf_normal, normal_distribution
    d = normal_distribution().init(mean, sd)
    return cdf_normal(d, x)
def boost_normal_logcdf(x, mean, sd):
    from .distributions.detail.derived_accessors import logcdf_normal
    from .distributions.normal import normal_distribution
    d = normal_distribution().init(mean, sd)
    return logcdf_normal(d, x)
def boost_normal_sf(x, mean, sd):
    from .distributions.complement import complement
    from .distributions.normal import cdf_normal_complement, normal_distribution
    d = normal_distribution().init(mean, sd)
    return cdf_normal_complement(complement(d, x))
def boost_normal_quantile(prob, mean, sd):
    from .distributions.normal import normal_distribution, quantile_normal
    d = normal_distribution().init(mean, sd)
    return quantile_normal(d, prob)
def boost_normal_isf(tail, mean, sd):
    from .distributions.complement import complement
    from .distributions.normal import normal_distribution, quantile_normal_complement
    d = normal_distribution().init(mean, sd)
    return quantile_normal_complement(complement(d, tail))
def boost_normal_hazard(x, mean, sd):
    from .distributions.detail.derived_accessors import hazard_normal
    from .distributions.normal import normal_distribution
    d = normal_distribution().init(mean, sd)
    return hazard_normal(d, x)
def boost_normal_chf(x, mean, sd):
    from .distributions.detail.derived_accessors import chf_normal
    from .distributions.normal import normal_distribution
    d = normal_distribution().init(mean, sd)
    return chf_normal(d, x)
def boost_normal_distribution(mean, sd, points):
    from .distributions.normal import normal_distribution
    d = normal_distribution().init(mean, sd)
    return describe_normal(d, points, False)
def boost_pareto_pdf(x, scale, shape):
    from .distributions.pareto import pareto_distribution, pdf_pareto
    d = pareto_distribution().init(scale, shape)
    return pdf_pareto(d, x)
def boost_pareto_logpdf(x, scale, shape):
    from .distributions.detail.derived_accessors import logpdf_pareto
    from .distributions.pareto import pareto_distribution
    d = pareto_distribution().init(scale, shape)
    return logpdf_pareto(d, x)
def boost_pareto_cdf(x, scale, shape):
    from .distributions.pareto import cdf_pareto, pareto_distribution
    d = pareto_distribution().init(scale, shape)
    return cdf_pareto(d, x)
def boost_pareto_logcdf(x, scale, shape):
    from .distributions.pareto import logcdf_pareto, pareto_distribution
    d = pareto_distribution().init(scale, shape)
    return logcdf_pareto(d, x)
def boost_pareto_sf(x, scale, shape):
    from .distributions.complement import complement
    from .distributions.pareto import cdf_pareto_complement, pareto_distribution
    d = pareto_distribution().init(scale, shape)
    return cdf_pareto_complement(complement(d, x))
def boost_pareto_quantile(prob, scale, shape):
    from .distributions.pareto import pareto_distribution, quantile_pareto
    d = pareto_distribution().init(scale, shape)
    return quantile_pareto(d, prob)
def boost_pareto_isf(tail, scale, shape):
    from .distributions.complement import complement
    from .distributions.pareto import pareto_distribution, quantile_pareto_complement
    d = pareto_distribution().init(scale, shape)
    return quantile_pareto_complement(complement(d, tail))
def boost_pareto_hazard(x, scale, shape):
    from .distributions.detail.derived_accessors import hazard_pareto
    from .distributions.pareto import pareto_distribution
    d = pareto_distribution().init(scale, shape)
    return hazard_pareto(d, x)
def boost_pareto_chf(x, scale, shape):
    from .distributions.detail.derived_accessors import chf_pareto
    from .distributions.pareto import pareto_distribution
    d = pareto_distribution().init(scale, shape)
    return chf_pareto(d, x)
def boost_pareto_distribution(scale, shape, points):
    from .distributions.pareto import pareto_distribution
    d = pareto_distribution().init(scale, shape)
    return describe_pareto(d, points, False)
def boost_poisson_pdf(x, mean):
    from .distributions.poisson import pdf_poisson, poisson_distribution
    d = poisson_distribution().init(mean)
    return pdf_poisson(d, x)
def boost_poisson_logpdf(x, mean):
    from .distributions.poisson import logpdf_poisson, poisson_distribution
    d = poisson_distribution().init(mean)
    return logpdf_poisson(d, x)
def boost_poisson_cdf(x, mean):
    from .distributions.poisson import cdf_poisson, poisson_distribution
    d = poisson_distribution().init(mean)
    return cdf_poisson(d, x)
def boost_poisson_logcdf(x, mean):
    from .distributions.poisson import logcdf_poisson, poisson_distribution
    d = poisson_distribution().init(mean)
    return logcdf_poisson(d, x)
def boost_poisson_sf(x, mean):
    from .distributions.complement import complement
    from .distributions.poisson import cdf_poisson_complement, poisson_distribution
    d = poisson_distribution().init(mean)
    return cdf_poisson_complement(complement(d, x))
def boost_poisson_quantile(prob, mean):
    from .distributions.poisson import poisson_distribution, quantile_poisson
    d = poisson_distribution().init(mean)
    return quantile_poisson(d, prob)
def boost_poisson_isf(tail, mean):
    from .distributions.complement import complement
    from .distributions.poisson import poisson_distribution, quantile_poisson_complement
    d = poisson_distribution().init(mean)
    return quantile_poisson_complement(complement(d, tail))
def boost_poisson_hazard(x, mean):
    from .distributions.detail.derived_accessors import hazard_poisson
    from .distributions.poisson import poisson_distribution
    d = poisson_distribution().init(mean)
    return hazard_poisson(d, x)
def boost_poisson_chf(x, mean):
    from .distributions.detail.derived_accessors import chf_poisson
    from .distributions.poisson import poisson_distribution
    d = poisson_distribution().init(mean)
    return chf_poisson(d, x)
def boost_poisson_distribution(mean, points):
    from .distributions.poisson import poisson_distribution
    d = poisson_distribution().init(mean)
    return describe_poisson(d, points, True)
def boost_rayleigh_pdf(x, sigma):
    from .distributions.rayleigh import pdf_rayleigh, rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return pdf_rayleigh(d, x)
def boost_rayleigh_logpdf(x, sigma):
    from .distributions.rayleigh import logpdf_rayleigh, rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return logpdf_rayleigh(d, x)
def boost_rayleigh_cdf(x, sigma):
    from .distributions.rayleigh import cdf_rayleigh, rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return cdf_rayleigh(d, x)
def boost_rayleigh_logcdf(x, sigma):
    from .distributions.rayleigh import logcdf_rayleigh, rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return logcdf_rayleigh(d, x)
def boost_rayleigh_sf(x, sigma):
    from .distributions.complement import complement
    from .distributions.rayleigh import cdf_rayleigh_complement, rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return cdf_rayleigh_complement(complement(d, x))
def boost_rayleigh_quantile(prob, sigma):
    from .distributions.rayleigh import quantile_rayleigh, rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return quantile_rayleigh(d, prob)
def boost_rayleigh_isf(tail, sigma):
    from .distributions.complement import complement
    from .distributions.rayleigh import quantile_rayleigh_complement, rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return quantile_rayleigh_complement(complement(d, tail))
def boost_rayleigh_hazard(x, sigma):
    from .distributions.detail.derived_accessors import hazard_rayleigh
    from .distributions.rayleigh import rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return hazard_rayleigh(d, x)
def boost_rayleigh_chf(x, sigma):
    from .distributions.detail.derived_accessors import chf_rayleigh
    from .distributions.rayleigh import rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return chf_rayleigh(d, x)
def boost_rayleigh_distribution(sigma, points):
    from .distributions.rayleigh import rayleigh_distribution
    d = rayleigh_distribution().init(sigma)
    return describe_rayleigh(d, points, False)
def boost_saspoint5_pdf(x, location, scale):
    from .distributions.saspoint5 import pdf_saspoint5, saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return pdf_saspoint5(d, x)
def boost_saspoint5_logpdf(x, location, scale):
    from .distributions.detail.derived_accessors import logpdf_saspoint5
    from .distributions.saspoint5 import saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return logpdf_saspoint5(d, x)
def boost_saspoint5_cdf(x, location, scale):
    from .distributions.saspoint5 import cdf_saspoint5, saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return cdf_saspoint5(d, x)
def boost_saspoint5_logcdf(x, location, scale):
    from .distributions.detail.derived_accessors import logcdf_saspoint5
    from .distributions.saspoint5 import saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return logcdf_saspoint5(d, x)
def boost_saspoint5_sf(x, location, scale):
    from .distributions.complement import complement
    from .distributions.saspoint5 import cdf_saspoint5_complement, saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return cdf_saspoint5_complement(complement(d, x))
def boost_saspoint5_quantile(prob, location, scale):
    from .distributions.saspoint5 import quantile_saspoint5, saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return quantile_saspoint5(d, prob)
def boost_saspoint5_isf(tail, location, scale):
    from .distributions.complement import complement
    from .distributions.saspoint5 import quantile_saspoint5_complement, saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return quantile_saspoint5_complement(complement(d, tail))
def boost_saspoint5_hazard(x, location, scale):
    from .distributions.detail.derived_accessors import hazard_saspoint5
    from .distributions.saspoint5 import saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return hazard_saspoint5(d, x)
def boost_saspoint5_chf(x, location, scale):
    from .distributions.detail.derived_accessors import chf_saspoint5
    from .distributions.saspoint5 import saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return chf_saspoint5(d, x)
def boost_saspoint5_distribution(location, scale, points):
    from .distributions.saspoint5 import saspoint5_distribution
    d = saspoint5_distribution().init(location, scale)
    return describe_saspoint5(d, points, False)
def boost_skew_normal_pdf(x, location, scale, shape):
    from .distributions.skew_normal import pdf_skew_normal, skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return pdf_skew_normal(d, x)
def boost_skew_normal_logpdf(x, location, scale, shape):
    from .distributions.detail.derived_accessors import logpdf_skew_normal
    from .distributions.skew_normal import skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return logpdf_skew_normal(d, x)
def boost_skew_normal_cdf(x, location, scale, shape):
    from .distributions.skew_normal import cdf_skew_normal, skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return cdf_skew_normal(d, x)
def boost_skew_normal_logcdf(x, location, scale, shape):
    from .distributions.detail.derived_accessors import logcdf_skew_normal
    from .distributions.skew_normal import skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return logcdf_skew_normal(d, x)
def boost_skew_normal_sf(x, location, scale, shape):
    from .distributions.complement import complement
    from .distributions.skew_normal import cdf_skew_normal_complement, skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return cdf_skew_normal_complement(complement(d, x))
def boost_skew_normal_quantile(prob, location, scale, shape):
    from .distributions.skew_normal import quantile_skew_normal, skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return quantile_skew_normal(d, prob)
def boost_skew_normal_isf(tail, location, scale, shape):
    from .distributions.complement import complement
    from .distributions.skew_normal import quantile_skew_normal_complement, skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return quantile_skew_normal_complement(complement(d, tail))
def boost_skew_normal_hazard(x, location, scale, shape):
    from .distributions.detail.derived_accessors import hazard_skew_normal
    from .distributions.skew_normal import skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return hazard_skew_normal(d, x)
def boost_skew_normal_chf(x, location, scale, shape):
    from .distributions.detail.derived_accessors import chf_skew_normal
    from .distributions.skew_normal import skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return chf_skew_normal(d, x)
def boost_skew_normal_distribution(location, scale, shape, points):
    from .distributions.skew_normal import skew_normal_distribution
    d = skew_normal_distribution().init(location, scale, shape)
    return describe_skew_normal(d, points, False)
def boost_students_t_pdf(x, df):
    from .distributions.students_t import pdf_students_t, students_t_distribution
    d = students_t_distribution().init(df)
    return pdf_students_t(d, x)
def boost_students_t_logpdf(x, df):
    from .distributions.detail.derived_accessors import logpdf_students_t
    from .distributions.students_t import students_t_distribution
    d = students_t_distribution().init(df)
    return logpdf_students_t(d, x)
def boost_students_t_cdf(x, df):
    from .distributions.students_t import cdf_students_t, students_t_distribution
    d = students_t_distribution().init(df)
    return cdf_students_t(d, x)
def boost_students_t_logcdf(x, df):
    from .distributions.students_t import logcdf_students_t, students_t_distribution
    d = students_t_distribution().init(df)
    return logcdf_students_t(d, x)
def boost_students_t_sf(x, df):
    from .distributions.complement import complement
    from .distributions.students_t import cdf_students_t_complement, students_t_distribution
    d = students_t_distribution().init(df)
    return cdf_students_t_complement(complement(d, x))
def boost_students_t_quantile(prob, df):
    from .distributions.students_t import quantile_students_t, students_t_distribution
    d = students_t_distribution().init(df)
    return quantile_students_t(d, prob)
def boost_students_t_isf(tail, df):
    from .distributions.complement import complement
    from .distributions.students_t import quantile_students_t_complement, students_t_distribution
    d = students_t_distribution().init(df)
    return quantile_students_t_complement(complement(d, tail))
def boost_students_t_hazard(x, df):
    from .distributions.detail.derived_accessors import hazard_students_t
    from .distributions.students_t import students_t_distribution
    d = students_t_distribution().init(df)
    return hazard_students_t(d, x)
def boost_students_t_chf(x, df):
    from .distributions.detail.derived_accessors import chf_students_t
    from .distributions.students_t import students_t_distribution
    d = students_t_distribution().init(df)
    return chf_students_t(d, x)
def boost_students_t_distribution(df, points):
    from .distributions.students_t import students_t_distribution
    d = students_t_distribution().init(df)
    return describe_students_t(d, points, False)
def boost_triangular_pdf(x, lower, mode, upper):
    from .distributions.triangular import pdf_triangular, triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return pdf_triangular(d, x)
def boost_triangular_logpdf(x, lower, mode, upper):
    from .distributions.detail.derived_accessors import logpdf_triangular
    from .distributions.triangular import triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return logpdf_triangular(d, x)
def boost_triangular_cdf(x, lower, mode, upper):
    from .distributions.triangular import cdf_triangular, triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return cdf_triangular(d, x)
def boost_triangular_logcdf(x, lower, mode, upper):
    from .distributions.detail.derived_accessors import logcdf_triangular
    from .distributions.triangular import triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return logcdf_triangular(d, x)
def boost_triangular_sf(x, lower, mode, upper):
    from .distributions.complement import complement
    from .distributions.triangular import cdf_triangular_complement, triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return cdf_triangular_complement(complement(d, x))
def boost_triangular_quantile(prob, lower, mode, upper):
    from .distributions.triangular import quantile_triangular, triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return quantile_triangular(d, prob)
def boost_triangular_isf(tail, lower, mode, upper):
    from .distributions.complement import complement
    from .distributions.triangular import quantile_triangular_complement, triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return quantile_triangular_complement(complement(d, tail))
def boost_triangular_hazard(x, lower, mode, upper):
    from .distributions.detail.derived_accessors import hazard_triangular
    from .distributions.triangular import triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return hazard_triangular(d, x)
def boost_triangular_chf(x, lower, mode, upper):
    from .distributions.detail.derived_accessors import chf_triangular
    from .distributions.triangular import triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return chf_triangular(d, x)
def boost_triangular_distribution(lower, mode, upper, points):
    from .distributions.triangular import triangular_distribution
    d = triangular_distribution().init(lower, mode, upper)
    return describe_triangular(d, points, False)
def boost_uniform_pdf(x, lower, upper):
    from .distributions.uniform import pdf_uniform, uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return pdf_uniform(d, x)
def boost_uniform_logpdf(x, lower, upper):
    from .distributions.detail.derived_accessors import logpdf_uniform
    from .distributions.uniform import uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return logpdf_uniform(d, x)
def boost_uniform_cdf(x, lower, upper):
    from .distributions.uniform import cdf_uniform, uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return cdf_uniform(d, x)
def boost_uniform_logcdf(x, lower, upper):
    from .distributions.detail.derived_accessors import logcdf_uniform
    from .distributions.uniform import uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return logcdf_uniform(d, x)
def boost_uniform_sf(x, lower, upper):
    from .distributions.complement import complement
    from .distributions.uniform import cdf_uniform_complement, uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return cdf_uniform_complement(complement(d, x))
def boost_uniform_quantile(prob, lower, upper):
    from .distributions.uniform import quantile_uniform, uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return quantile_uniform(d, prob)
def boost_uniform_isf(tail, lower, upper):
    from .distributions.complement import complement
    from .distributions.uniform import quantile_uniform_complement, uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return quantile_uniform_complement(complement(d, tail))
def boost_uniform_hazard(x, lower, upper):
    from .distributions.detail.derived_accessors import hazard_uniform
    from .distributions.uniform import uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return hazard_uniform(d, x)
def boost_uniform_chf(x, lower, upper):
    from .distributions.detail.derived_accessors import chf_uniform
    from .distributions.uniform import uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return chf_uniform(d, x)
def boost_uniform_distribution(lower, upper, points):
    from .distributions.uniform import uniform_distribution
    d = uniform_distribution().init(lower, upper)
    return describe_uniform(d, points, False)
def boost_von_mises_pdf(x, mean, concentration):
    from .distributions.von_mises import pdf_von_mises, von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return pdf_von_mises(d, x)
def boost_von_mises_logpdf(x, mean, concentration):
    from .distributions.detail.derived_accessors import logpdf_von_mises
    from .distributions.von_mises import von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return logpdf_von_mises(d, x)
def boost_von_mises_cdf(x, mean, concentration):
    from .distributions.von_mises import cdf_von_mises, von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return cdf_von_mises(d, x)
def boost_von_mises_logcdf(x, mean, concentration):
    from .distributions.detail.derived_accessors import logcdf_von_mises
    from .distributions.von_mises import von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return logcdf_von_mises(d, x)
def boost_von_mises_sf(x, mean, concentration):
    from .distributions.complement import complement
    from .distributions.von_mises import cdf_von_mises_complement, von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return cdf_von_mises_complement(complement(d, x))
def boost_von_mises_quantile(prob, mean, concentration):
    from .distributions.von_mises import quantile_von_mises, von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return quantile_von_mises(d, prob)
def boost_von_mises_isf(tail, mean, concentration):
    from .distributions.complement import complement
    from .distributions.von_mises import quantile_von_mises_complement, von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return quantile_von_mises_complement(complement(d, tail))
def boost_von_mises_hazard(x, mean, concentration):
    from .distributions.detail.derived_accessors import hazard_von_mises
    from .distributions.von_mises import von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return hazard_von_mises(d, x)
def boost_von_mises_chf(x, mean, concentration):
    from .distributions.detail.derived_accessors import chf_von_mises
    from .distributions.von_mises import von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return chf_von_mises(d, x)
def boost_von_mises_distribution(mean, concentration, points):
    from .distributions.von_mises import von_mises_distribution
    d = von_mises_distribution().init(mean, concentration)
    return describe_von_mises(d, points, False)
def boost_weibull_pdf(x, shape, scale):
    from .distributions.weibull import pdf_weibull, weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return pdf_weibull(d, x)
def boost_weibull_logpdf(x, shape, scale):
    from .distributions.weibull import logpdf_weibull, weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return logpdf_weibull(d, x)
def boost_weibull_cdf(x, shape, scale):
    from .distributions.weibull import cdf_weibull, weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return cdf_weibull(d, x)
def boost_weibull_logcdf(x, shape, scale):
    from .distributions.weibull import logcdf_weibull, weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return logcdf_weibull(d, x)
def boost_weibull_sf(x, shape, scale):
    from .distributions.complement import complement
    from .distributions.weibull import cdf_weibull_complement, weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return cdf_weibull_complement(complement(d, x))
def boost_weibull_quantile(prob, shape, scale):
    from .distributions.weibull import quantile_weibull, weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return quantile_weibull(d, prob)
def boost_weibull_isf(tail, shape, scale):
    from .distributions.complement import complement
    from .distributions.weibull import quantile_weibull_complement, weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return quantile_weibull_complement(complement(d, tail))
def boost_weibull_hazard(x, shape, scale):
    from .distributions.detail.derived_accessors import hazard_weibull
    from .distributions.weibull import weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return hazard_weibull(d, x)
def boost_weibull_chf(x, shape, scale):
    from .distributions.detail.derived_accessors import chf_weibull
    from .distributions.weibull import weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return chf_weibull(d, x)
def boost_weibull_distribution(shape, scale, points):
    from .distributions.weibull import weibull_distribution
    d = weibull_distribution().init(shape, scale)
    return describe_weibull(d, points, False)
