"""skew_normal

Copyright Benjamin Sobotta 2012

Translated from boost/math/distributions/skew_normal.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf

function_24 = 'boost::math::skew_normal_distribution<%1%>::skew_normal_distribution'
_function_25 = None
def function_25():
    global _function_25
    if _function_25 is None:
        _function_25 = 'boost::math::pdf(const skew_normal_distribution<%1%>&, %1%)'
    return _function_25
_function_26 = None
def function_26():
    global _function_26
    if _function_26 is None:
        _function_26 = 'boost::math::cdf(const skew_normal_distribution<%1%>&, %1%)'
    return _function_26
_function_27 = None
def function_27():
    global _function_27
    if _function_27 is None:
        _function_27 = 'boost::math::cdf(const complement(skew_normal_distribution<%1%>&), %1%)'
    return _function_27
_function_28 = None
def function_28():
    global _function_28
    if _function_28 is None:
        _function_28 = 'boost::math::quantile(const skew_normal_distribution<%1%>&, %1%)'
    return _function_28
_function_29 = None
def function_29():
    global _function_29
    if _function_29 is None:
        _function_29 = 'boost::math::quantile(const complement(skew_normal_distribution<%1%>&), %1%)'
    return _function_29
_function_30 = None
def function_30():
    global _function_30
    if _function_30 is None:
        _function_30 = 'boost::math::mode(const skew_normal_distribution<%1%>&, %1%)'
    return _function_30
shapes = [0.0, 0.0001, 0.000206913808111479, 0.0004281332398719396, 0.0008858667904100823, 0.001832980710832436, 0.00379269019073225, 0.007847599703514606, 0.01623776739188722, 0.03359818286283781, 0.06951927961775606, 0.1438449888287663, 0.2976351441631319, 0.615848211066026, 1.274274985703135, 2.636650898730361, 5.455594781168514, 11.28837891684688, 23.35721469090121, 48.32930238571753, 100.0]
guess = [0.0, 5.000050000525391e-05, 0.0001500015000148736, 0.000350003500035001, 0.000750007500075256, 0.001450014500145258, 0.00305003050030539, 0.006250062500624765, 0.01295012950129504, 0.02675026750267495, 0.05525055250552491, 0.1132511325113255, 0.2249522495224952, 0.3992539925399257, 0.5353553535535358, 0.4954549545495457, 0.3524535245352451, 0.2182521825218249, 0.1256512565125654, 0.06945069450694508, 0.0373503735037346]
def check_skew_normal_shape(function, shape, result):
    if not _isfinite(shape):
        result[0][result[1]] = _raise_domain_error(function, 'Shape parameter is %1%, but must be finite!', shape)
        return False
    return True
def skew_normal_tail_integral(x, shape, upper):
    std_normal = normal_distribution().init(0.0, 1.0)
    integrator = exp_sinh(9)
    direction = 1.0 if upper else -1.0
    def f1(t):
        z = x + direction * t
        return 2.0 * pdf_normal(std_normal, z) * cdf_normal(std_normal, shape * z)
    integrand = f1
    return integrator.integrate_2(integrand, 1.7763568394002505e-15, None, None, None)
class skew_normal_distribution():
    def __init__(self):
        self.location_ = 0.0
        self.scale_ = 0.0
        self.shape_ = 0.0
    def init(self, l_location, l_scale, l_shape):
        self.location_ = l_location
        self.scale_ = l_scale
        self.shape_ = l_shape
        result = [0.0]
        check_scale(function_24, l_scale, (result, 0))
        check_location(function_24, l_location, (result, 0))
        check_skew_normal_shape(function_24, l_shape, (result, 0))
        return self
    def location(self):
        return self.location_
    def scale(self):
        return self.scale_
    def shape(self):
        return self.shape_
def support_skew_normal(_a):
    return [-1.7976931348623157e+308, 1.7976931348623157e+308]
def pdf_skew_normal(dist, x):
    scale = dist.scale()
    location = dist.location()
    shape = dist.shape()
    result = [0.0]
    if 0 == int(check_scale(function_25(), scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function_25(), location, (result, 0))):
        return result[0]
    if 0 == int(check_skew_normal_shape(function_25(), shape, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    if 0 == int(check_x_3(function_25(), x, (result, 0))):
        return result[0]
    transformed_x = _div(x - location, scale)
    std_normal = normal_distribution().init(0.0, 1.0)
    result[0] = _div(pdf_normal(std_normal, transformed_x) * cdf_normal(std_normal, shape * transformed_x) * 2.0, scale)
    return result[0]
def cdf_skew_normal(dist, x):
    scale = dist.scale()
    location = dist.location()
    shape = dist.shape()
    result = [0.0]
    if 0 == int(check_scale(function_26(), scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function_26(), location, (result, 0))):
        return result[0]
    if 0 == int(check_skew_normal_shape(function_26(), shape, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 0.0
        return 1.0
    if 0 == int(check_x_3(function_26(), x, (result, 0))):
        return result[0]
    transformed_x = _div(x - location, scale)
    std_normal = normal_distribution().init(0.0, 1.0)
    normal_cdf = cdf_normal(std_normal, transformed_x)
    result[0] = normal_cdf - owens_t_3(transformed_x, shape) * 2.0
    if (shape > 0.0 and transformed_x < 0.0) and result[0] < normal_cdf/8.0:
        result[0] = skew_normal_tail_integral(transformed_x, shape, False)
    return result[0]
def cdf_skew_normal_complement(c):
    scale = c.dist.scale()
    location = c.dist.location()
    shape = c.dist.shape()
    x = c.param
    if _isinf(x):
        if x < 0.0:
            return 1.0
        return 0.0
    result = [0.0]
    if 0 == int(check_scale(function_27(), scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function_27(), location, (result, 0))):
        return result[0]
    if 0 == int(check_skew_normal_shape(function_27(), shape, (result, 0))):
        return result[0]
    if 0 == int(check_x_3(function_27(), x, (result, 0))):
        return result[0]
    transformed_x = _div(x - location, scale)
    std_normal = normal_distribution().init(0.0, 1.0)
    normal_cdf = cdf_normal_complement(complement(std_normal, transformed_x))
    result[0] = normal_cdf + owens_t_3(transformed_x, shape) * 2.0
    if (shape < 0.0 and transformed_x > 0.0) and result[0] < normal_cdf/8.0:
        result[0] = skew_normal_tail_integral(transformed_x, shape, True)
    return result[0]
def mean_skew_normal(dist):
    return dist.location() + _div(dist.scale() * dist.shape(), _sqrt(3.141592653589793 + 3.141592653589793 * dist.shape() * dist.shape())) * 1.4142135623730951
def variance_skew_normal(dist):
    delta2 = _div(1.0, 1.0 + _div(1.0, dist.shape() * dist.shape())) if dist.shape() != 0.0 else 0.0
    variance = dist.scale() * dist.scale() * (1.0 - 0.6366197723675814 * delta2)
    return variance
class skew_normal_mode_functor():
    def __init__(self, dist):
        self.distribution = _cp(dist)
    def __call__(self, x):
        std_normal = normal_distribution().init(0.0, 1.0)
        shape = self.distribution.shape()
        pdf_x = pdf_skew_normal(self.distribution, x)
        normpdf_x = pdf_normal(std_normal, x)
        normpdf_ax = pdf_normal(std_normal, x * shape)
        fx = 2.0 * shape * normpdf_ax * normpdf_x - x * pdf_x
        dx = 2.0 * shape * x * normpdf_x * normpdf_ax * (1.0 + shape * shape) + pdf_x + x * fx
        return [fx, -dx]
def mode_skew_normal(dist):
    scale = dist.scale()
    location = dist.location()
    shape = dist.shape()
    result = [0.0]
    if 0 == int(check_scale(function_30(), scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function_30(), location, (result, 0))):
        return result[0]
    if 0 == int(check_skew_normal_shape(function_30(), shape, (result, 0))):
        return result[0]
    if shape == 0.0:
        return location
    if shape < 0.0:
        D = skew_normal_distribution().init(0.0, 1.0, -shape)
        result[0] = mode_skew_normal(D)
        result[0] = location - scale * result[0]
        return result[0]
    result_ptr = _lower_bound((shapes, 0), _padd((shapes, 0), 21), shape)
    d = result_ptr[1] - (shapes, 0)[1]
    search_min = 0.0
    search_max = 0.550000011920929
    if d < 21:
        result[0] = guess[d - 1] + _div(guess[d] - guess[d - 1], shapes[d] - shapes[d - 1]) * (shape - shapes[d - 1])
    else:
        result[0] = 9.999999747378752e-05
        search_max = 0.06945069450694508
    get_digits = 53
    max_iter = [200]
    helper = skew_normal_distribution().init(0.0, 1.0, shape)
    result[0] = newton_raphson_iterate_6(skew_normal_mode_functor(_cp(helper)), result[0], search_min, search_max, 53, (max_iter, 0))
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function_30(), 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result[0])
    result[0] = result[0] * scale + location
    return result[0]
def skewness_skew_normal(dist):
    delta = _div(dist.shape(), _sqrt(1.0 + dist.shape() * dist.shape()))
    return _div(0.4292036732051034 * _pow(0.7978845608028654 * delta, 3), _pow(1.0 - 0.6366197723675814 * delta * delta, 1.5))
def kurtosis_skew_normal(dist):
    return kurtosis_excess_skew_normal(dist) + 3.0
def kurtosis_excess_skew_normal(dist):
    delta2 = _div(1.0, 1.0 + _div(1.0, dist.shape() * dist.shape())) if dist.shape() != 0.0 else 0.0
    x = 1.0 - 0.6366197723675814 * delta2
    y = 0.6366197723675814 * delta2
    return _div(0.28318530717958645 * y * y, x * x)
def quantile_skew_normal(dist, p):
    scale = dist.scale()
    location = dist.location()
    shape = dist.shape()
    result = [0.0]
    if 0 == int(check_scale(function_28(), scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function_28(), location, (result, 0))):
        return result[0]
    if 0 == int(check_skew_normal_shape(function_28(), shape, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function_28(), p, (result, 0))):
        return result[0]
    x = -erfc_inv(2.0 * p) * 1.4142135623730951
    if shape != 0.0:
        skew = skewness_skew_normal(dist)
        exk = kurtosis_excess_skew_normal(dist)
        x = x + ((x * x - 1.0) * skew)/6.0 + (x * (x * x - 3.0) * exk)/24.0 - (x * (2.0 * x * x - 5.0) * skew * skew)/36.0
    if shape == 0.0:
        return standard_deviation_skew_normal(dist) * x + mean_skew_normal(dist)
    standard_dist = skew_normal_distribution().init(0.0, 1.0, shape)
    result[0] = standard_deviation_skew_normal(standard_dist) * x + mean_skew_normal(standard_dist)
    get_digits = 53
    max_iter = [200]
    if result[0] == 0.0:
        result[0] = 2.2250738585072014e-308
    fun = (lambda z: cdf_skew_normal(standard_dist, z) - p)
    f_result = fun(result[0])
    if f_result == 0.0:
        return location + scale * result[0]
    if f_result * result[0] > 0.0:
        f_zero = fun(0.0)
        if f_zero * f_result > 0.0:
            result[0] = -result[0]
            f_result = fun(result[0])
    scaling_factor = 1.25
    if f_result * result[0] > 0.0:
        scaling_factor = 16.0
    p_result = bracket_and_solve_root(fun, result[0], scaling_factor, True, eps_tolerance(53), (max_iter, 0))
    result[0] = (p_result[0] + p_result[1])/2.0
    step = _div(fun(result[0]), pdf_skew_normal(standard_dist, result[0]))
    if result[0] - step <= p_result[0]:
        result[0] = p_result[0]
    elif result[0] - step >= p_result[1]:
        result[0] = p_result[1]
    else:
        result[0] -= step
    result[0] = location + scale * result[0]
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function_28(), 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result[0])
    return result[0]
def quantile_skew_normal_complement(c):
    scale = c.dist.scale()
    location = c.dist.location()
    shape = c.dist.shape()
    result = [0.0]
    if 0 == int(check_scale(function_29(), scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function_29(), location, (result, 0))):
        return result[0]
    if 0 == int(check_skew_normal_shape(function_29(), shape, (result, 0))):
        return result[0]
    q = c.param
    if 0 == int(check_probability(function_29(), q, (result, 0))):
        return result[0]
    D = skew_normal_distribution().init(-location, scale, -shape)
    result[0] = -quantile_skew_normal(D, q)
    return result[0]

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale, check_x_3
from ..distributions.detail.derived_accessors import standard_deviation_skew_normal
from ..distributions.normal import cdf_normal, cdf_normal_complement, normal_distribution, pdf_normal
from ..quadrature.exp_sinh import exp_sinh
from ..special_functions.detail.erf_inv import erfc_inv
from ..special_functions.owens_t import owens_t_3
from ..tools.roots import newton_raphson_iterate_6
from ..tools.toms748_solve import bracket_and_solve_root, eps_tolerance
