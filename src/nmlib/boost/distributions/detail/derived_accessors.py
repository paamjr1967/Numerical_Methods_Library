"""derived_accessors

Copyright John Maddock 2006.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/detail/derived_accessors.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def standard_deviation_arcsine(dist):
    from ...distributions.arcsine import variance_arcsine
    return _sqrt(variance_arcsine(dist))
def standard_deviation_bernoulli(dist):
    from ...distributions.bernoulli import variance_bernoulli
    return _sqrt(variance_bernoulli(dist))
def standard_deviation_beta(dist):
    from ...distributions.beta import variance_beta
    return _sqrt(variance_beta(dist))
def standard_deviation_binomial(dist):
    from ...distributions.binomial import variance_binomial
    return _sqrt(variance_binomial(dist))
def standard_deviation_cauchy(dist):
    from ...distributions.cauchy import variance_cauchy
    return _sqrt(variance_cauchy(dist))
def standard_deviation_chi_squared(dist):
    from ...distributions.chi_squared import variance_chi_squared
    return _sqrt(variance_chi_squared(dist))
def standard_deviation_fisher_f(dist):
    from ...distributions.fisher_f import variance_fisher_f
    return _sqrt(variance_fisher_f(dist))
def standard_deviation_gamma(dist):
    from ...distributions.gamma import variance_gamma
    return _sqrt(variance_gamma(dist))
def standard_deviation_geometric(dist):
    from ...distributions.geometric import variance_geometric
    return _sqrt(variance_geometric(dist))
def standard_deviation_holtsmark(dist):
    from ...distributions.holtsmark import variance_holtsmark
    return _sqrt(variance_holtsmark(dist))
def standard_deviation_hyperexponential(dist):
    from ...distributions.hyperexponential import variance_hyperexponential
    return _sqrt(variance_hyperexponential(dist))
def standard_deviation_hypergeometric(dist):
    from ...distributions.hypergeometric import variance_hypergeometric
    return _sqrt(variance_hypergeometric(dist))
def standard_deviation_inverse_chi_squared(dist):
    from ...distributions.inverse_chi_squared import variance_inverse_chi_squared
    return _sqrt(variance_inverse_chi_squared(dist))
def standard_deviation_inverse_gamma(dist):
    from ...distributions.inverse_gamma import variance_inverse_gamma
    return _sqrt(variance_inverse_gamma(dist))
def standard_deviation_kolmogorov_smirnov(dist):
    from ...distributions.kolmogorov_smirnov import variance_kolmogorov_smirnov
    return _sqrt(variance_kolmogorov_smirnov(dist))
def standard_deviation_landau(dist):
    from ...distributions.landau import variance_landau
    return _sqrt(variance_landau(dist))
def standard_deviation_logistic(dist):
    from ...distributions.logistic import variance_logistic
    return _sqrt(variance_logistic(dist))
def standard_deviation_lognormal(dist):
    from ...distributions.lognormal import variance_lognormal
    return _sqrt(variance_lognormal(dist))
def standard_deviation_mapairy(dist):
    from ...distributions.mapairy import variance_mapairy
    return _sqrt(variance_mapairy(dist))
def standard_deviation_negative_binomial(dist):
    from ...distributions.negative_binomial import variance_negative_binomial
    return _sqrt(variance_negative_binomial(dist))
def standard_deviation_non_central_beta(dist):
    from ...distributions.non_central_beta import variance_non_central_beta
    return _sqrt(variance_non_central_beta(dist))
def standard_deviation_non_central_chi_squared(dist):
    from ...distributions.non_central_chi_squared import variance_non_central_chi_squared
    return _sqrt(variance_non_central_chi_squared(dist))
def standard_deviation_non_central_f(dist):
    from ...distributions.non_central_f import variance_non_central_f
    return _sqrt(variance_non_central_f(dist))
def standard_deviation_non_central_t(dist):
    from ...distributions.non_central_t import variance_non_central_t
    return _sqrt(variance_non_central_t(dist))
def standard_deviation_pareto(dist):
    from ...distributions.pareto import variance_pareto
    return _sqrt(variance_pareto(dist))
def standard_deviation_poisson(dist):
    from ...distributions.poisson import variance_poisson
    return _sqrt(variance_poisson(dist))
def standard_deviation_rayleigh(dist):
    from ...distributions.rayleigh import variance_rayleigh
    return _sqrt(variance_rayleigh(dist))
def standard_deviation_saspoint5(dist):
    from ...distributions.saspoint5 import variance_saspoint5
    return _sqrt(variance_saspoint5(dist))
def standard_deviation_skew_normal(dist):
    from ...distributions.skew_normal import variance_skew_normal
    return _sqrt(variance_skew_normal(dist))
def standard_deviation_students_t(dist):
    from ...distributions.students_t import variance_students_t
    return _sqrt(variance_students_t(dist))
def standard_deviation_triangular(dist):
    from ...distributions.triangular import variance_triangular
    return _sqrt(variance_triangular(dist))
def standard_deviation_uniform(dist):
    from ...distributions.uniform import variance_uniform
    return _sqrt(variance_uniform(dist))
def standard_deviation_weibull(dist):
    from ...distributions.weibull import variance_weibull
    return _sqrt(variance_weibull(dist))
def variance_exponential(dist):
    from ...distributions.exponential import standard_deviation_exponential
    result = standard_deviation_exponential(dist)
    return result * result
def variance_extreme_value(dist):
    from ...distributions.extreme_value import standard_deviation_extreme_value
    result = standard_deviation_extreme_value(dist)
    return result * result
def variance_inverse_gaussian(dist):
    from ...distributions.inverse_gaussian import standard_deviation_inverse_gaussian
    result = standard_deviation_inverse_gaussian(dist)
    return result * result
def variance_laplace(dist):
    from ...distributions.laplace import standard_deviation_laplace
    result = standard_deviation_laplace(dist)
    return result * result
def variance_normal(dist):
    from ...distributions.normal import standard_deviation_normal
    result = standard_deviation_normal(dist)
    return result * result
def hazard_arcsine(dist, x):
    from ...distributions.arcsine import cdf_arcsine_complement, pdf_arcsine
    from ...distributions.complement import complement
    p = cdf_arcsine_complement(complement(dist, x))
    d = pdf_arcsine(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_bernoulli(dist, x):
    from ...distributions.bernoulli import cdf_bernoulli_complement, pdf_bernoulli
    from ...distributions.complement import complement
    p = cdf_bernoulli_complement(complement(dist, x))
    d = pdf_bernoulli(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_beta(dist, x):
    from ...distributions.beta import cdf_beta_complement, pdf_beta
    from ...distributions.complement import complement
    p = cdf_beta_complement(complement(dist, x))
    d = pdf_beta(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_binomial(dist, x):
    from ...distributions.binomial import cdf_binomial_complement, pdf_binomial
    from ...distributions.complement import complement
    p = cdf_binomial_complement(complement(dist, x))
    d = pdf_binomial(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_cauchy(dist, x):
    from ...distributions.cauchy import cdf_cauchy_complement, pdf_cauchy
    from ...distributions.complement import complement
    p = cdf_cauchy_complement(complement(dist, x))
    d = pdf_cauchy(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_chi_squared(dist, x):
    from ...distributions.chi_squared import cdf_chi_squared_complement, pdf_chi_squared
    from ...distributions.complement import complement
    p = cdf_chi_squared_complement(complement(dist, x))
    d = pdf_chi_squared(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_exponential(dist, x):
    from ...distributions.complement import complement
    from ...distributions.exponential import cdf_exponential_complement, pdf_exponential
    p = cdf_exponential_complement(complement(dist, x))
    d = pdf_exponential(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_extreme_value(dist, x):
    from ...distributions.complement import complement
    from ...distributions.extreme_value import cdf_extreme_value_complement, pdf_extreme_value
    p = cdf_extreme_value_complement(complement(dist, x))
    d = pdf_extreme_value(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_fisher_f(dist, x):
    from ...distributions.complement import complement
    from ...distributions.fisher_f import cdf_fisher_f_complement, pdf_fisher_f
    p = cdf_fisher_f_complement(complement(dist, x))
    d = pdf_fisher_f(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_gamma(dist, x):
    from ...distributions.complement import complement
    from ...distributions.gamma import cdf_gamma_complement, pdf_gamma
    p = cdf_gamma_complement(complement(dist, x))
    d = pdf_gamma(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_generalized_extreme_value(dist, x):
    from ...distributions.complement import complement
    from ...distributions.generalized_extreme_value import cdf_generalized_extreme_value_complement, pdf_generalized_extreme_value
    p = cdf_generalized_extreme_value_complement(complement(dist, x))
    d = pdf_generalized_extreme_value(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_geometric(dist, x):
    from ...distributions.complement import complement
    from ...distributions.geometric import cdf_geometric_complement, pdf_geometric
    p = cdf_geometric_complement(complement(dist, x))
    d = pdf_geometric(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_holtsmark(dist, x):
    from ...distributions.complement import complement
    from ...distributions.holtsmark import cdf_holtsmark_complement, pdf_holtsmark
    p = cdf_holtsmark_complement(complement(dist, x))
    d = pdf_holtsmark(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_hyperexponential(dist, x):
    from ...distributions.complement import complement
    from ...distributions.hyperexponential import cdf_hyperexponential_complement, pdf_hyperexponential
    p = cdf_hyperexponential_complement(complement(dist, x))
    d = pdf_hyperexponential(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_hypergeometric(dist, x):
    from ...distributions.complement import complement
    from ...distributions.hypergeometric import cdf_hypergeometric_complement_2, pdf_hypergeometric_2
    p = cdf_hypergeometric_complement_2(complement(dist, x))
    d = pdf_hypergeometric_2(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_inverse_chi_squared(dist, x):
    from ...distributions.complement import complement
    from ...distributions.inverse_chi_squared import cdf_inverse_chi_squared_complement, pdf_inverse_chi_squared
    p = cdf_inverse_chi_squared_complement(complement(dist, x))
    d = pdf_inverse_chi_squared(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_inverse_gamma(dist, x):
    from ...distributions.complement import complement
    from ...distributions.inverse_gamma import cdf_inverse_gamma_complement, pdf_inverse_gamma
    p = cdf_inverse_gamma_complement(complement(dist, x))
    d = pdf_inverse_gamma(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_inverse_gaussian(dist, x):
    from ...distributions.complement import complement
    from ...distributions.inverse_gaussian import cdf_inverse_gaussian_complement, pdf_inverse_gaussian
    p = cdf_inverse_gaussian_complement(complement(dist, x))
    d = pdf_inverse_gaussian(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_kolmogorov_smirnov(dist, x):
    from ...distributions.complement import complement
    from ...distributions.kolmogorov_smirnov import cdf_kolmogorov_smirnov_complement, pdf_kolmogorov_smirnov
    p = cdf_kolmogorov_smirnov_complement(complement(dist, x))
    d = pdf_kolmogorov_smirnov(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_landau(dist, x):
    from ...distributions.complement import complement
    from ...distributions.landau import cdf_landau_complement, pdf_landau
    p = cdf_landau_complement(complement(dist, x))
    d = pdf_landau(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_laplace(dist, x):
    from ...distributions.complement import complement
    from ...distributions.laplace import cdf_laplace_complement, pdf_laplace
    p = cdf_laplace_complement(complement(dist, x))
    d = pdf_laplace(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_logistic(dist, x):
    from ...distributions.complement import complement
    from ...distributions.logistic import cdf_logistic_complement, pdf_logistic
    p = cdf_logistic_complement(complement(dist, x))
    d = pdf_logistic(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_lognormal(dist, x):
    from ...distributions.complement import complement
    from ...distributions.lognormal import cdf_lognormal_complement, pdf_lognormal
    p = cdf_lognormal_complement(complement(dist, x))
    d = pdf_lognormal(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_mapairy(dist, x):
    from ...distributions.complement import complement
    from ...distributions.mapairy import cdf_mapairy_complement, pdf_mapairy
    p = cdf_mapairy_complement(complement(dist, x))
    d = pdf_mapairy(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_negative_binomial(dist, x):
    from ...distributions.complement import complement
    from ...distributions.negative_binomial import cdf_negative_binomial_complement, pdf_negative_binomial
    p = cdf_negative_binomial_complement(complement(dist, x))
    d = pdf_negative_binomial(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_non_central_beta(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_beta import cdf_non_central_beta_complement, pdf_non_central_beta
    p = cdf_non_central_beta_complement(complement(dist, x))
    d = pdf_non_central_beta(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_non_central_chi_squared(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_chi_squared import cdf_non_central_chi_squared_complement, pdf_non_central_chi_squared
    p = cdf_non_central_chi_squared_complement(complement(dist, x))
    d = pdf_non_central_chi_squared(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_non_central_f(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_f import cdf_non_central_f_complement, pdf_non_central_f
    p = cdf_non_central_f_complement(complement(dist, x))
    d = pdf_non_central_f(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_non_central_t(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_t import cdf_non_central_t_complement, pdf_non_central_t
    p = cdf_non_central_t_complement(complement(dist, x))
    d = pdf_non_central_t(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_normal(dist, x):
    from ...distributions.complement import complement
    from ...distributions.normal import cdf_normal_complement, pdf_normal
    p = cdf_normal_complement(complement(dist, x))
    d = pdf_normal(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_pareto(dist, x):
    from ...distributions.complement import complement
    from ...distributions.pareto import cdf_pareto_complement, pdf_pareto
    p = cdf_pareto_complement(complement(dist, x))
    d = pdf_pareto(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_poisson(dist, x):
    from ...distributions.complement import complement
    from ...distributions.poisson import cdf_poisson_complement, pdf_poisson
    p = cdf_poisson_complement(complement(dist, x))
    d = pdf_poisson(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_rayleigh(dist, x):
    from ...distributions.complement import complement
    from ...distributions.rayleigh import cdf_rayleigh_complement, pdf_rayleigh
    p = cdf_rayleigh_complement(complement(dist, x))
    d = pdf_rayleigh(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_saspoint5(dist, x):
    from ...distributions.complement import complement
    from ...distributions.saspoint5 import cdf_saspoint5_complement, pdf_saspoint5
    p = cdf_saspoint5_complement(complement(dist, x))
    d = pdf_saspoint5(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_skew_normal(dist, x):
    from ...distributions.complement import complement
    from ...distributions.skew_normal import cdf_skew_normal_complement, pdf_skew_normal
    p = cdf_skew_normal_complement(complement(dist, x))
    d = pdf_skew_normal(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_students_t(dist, x):
    from ...distributions.complement import complement
    from ...distributions.students_t import cdf_students_t_complement, pdf_students_t
    p = cdf_students_t_complement(complement(dist, x))
    d = pdf_students_t(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_triangular(dist, x):
    from ...distributions.complement import complement
    from ...distributions.triangular import cdf_triangular_complement, pdf_triangular
    p = cdf_triangular_complement(complement(dist, x))
    d = pdf_triangular(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_uniform(dist, x):
    from ...distributions.complement import complement
    from ...distributions.uniform import cdf_uniform_complement, pdf_uniform
    p = cdf_uniform_complement(complement(dist, x))
    d = pdf_uniform(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_von_mises(dist, x):
    from ...distributions.complement import complement
    from ...distributions.von_mises import cdf_von_mises_complement, pdf_von_mises
    p = cdf_von_mises_complement(complement(dist, x))
    d = pdf_von_mises(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def hazard_weibull(dist, x):
    from ...distributions.complement import complement
    from ...distributions.weibull import cdf_weibull_complement, pdf_weibull
    p = cdf_weibull_complement(complement(dist, x))
    d = pdf_weibull(dist, x)
    if d > p * 1.7976931348623157e+308:
        return _raise_overflow_error('boost::math::hazard(const Distribution&, %1%)', None)
    if d == 0.0:
        return 0.0
    return _div(d, p)
def chf_arcsine(dist, x):
    from ...distributions.arcsine import cdf_arcsine_complement
    from ...distributions.complement import complement
    return -_log(cdf_arcsine_complement(complement(dist, x)))
def chf_bernoulli(dist, x):
    from ...distributions.bernoulli import cdf_bernoulli_complement
    from ...distributions.complement import complement
    return -_log(cdf_bernoulli_complement(complement(dist, x)))
def chf_beta(dist, x):
    from ...distributions.beta import cdf_beta_complement
    from ...distributions.complement import complement
    return -_log(cdf_beta_complement(complement(dist, x)))
def chf_binomial(dist, x):
    from ...distributions.binomial import cdf_binomial_complement
    from ...distributions.complement import complement
    return -_log(cdf_binomial_complement(complement(dist, x)))
def chf_cauchy(dist, x):
    from ...distributions.cauchy import cdf_cauchy_complement
    from ...distributions.complement import complement
    return -_log(cdf_cauchy_complement(complement(dist, x)))
def chf_chi_squared(dist, x):
    from ...distributions.chi_squared import cdf_chi_squared_complement
    from ...distributions.complement import complement
    return -_log(cdf_chi_squared_complement(complement(dist, x)))
def chf_exponential(dist, x):
    from ...distributions.complement import complement
    from ...distributions.exponential import cdf_exponential_complement
    return -_log(cdf_exponential_complement(complement(dist, x)))
def chf_extreme_value(dist, x):
    from ...distributions.complement import complement
    from ...distributions.extreme_value import cdf_extreme_value_complement
    return -_log(cdf_extreme_value_complement(complement(dist, x)))
def chf_fisher_f(dist, x):
    from ...distributions.complement import complement
    from ...distributions.fisher_f import cdf_fisher_f_complement
    return -_log(cdf_fisher_f_complement(complement(dist, x)))
def chf_gamma(dist, x):
    from ...distributions.complement import complement
    from ...distributions.gamma import cdf_gamma_complement
    return -_log(cdf_gamma_complement(complement(dist, x)))
def chf_generalized_extreme_value(dist, x):
    from ...distributions.complement import complement
    from ...distributions.generalized_extreme_value import cdf_generalized_extreme_value_complement
    return -_log(cdf_generalized_extreme_value_complement(complement(dist, x)))
def chf_geometric(dist, x):
    from ...distributions.complement import complement
    from ...distributions.geometric import cdf_geometric_complement
    return -_log(cdf_geometric_complement(complement(dist, x)))
def chf_holtsmark(dist, x):
    from ...distributions.complement import complement
    from ...distributions.holtsmark import cdf_holtsmark_complement
    return -_log(cdf_holtsmark_complement(complement(dist, x)))
def chf_hyperexponential(dist, x):
    from ...distributions.complement import complement
    from ...distributions.hyperexponential import cdf_hyperexponential_complement
    return -_log(cdf_hyperexponential_complement(complement(dist, x)))
def chf_hypergeometric(dist, x):
    from ...distributions.complement import complement
    from ...distributions.hypergeometric import cdf_hypergeometric_complement_2
    return -_log(cdf_hypergeometric_complement_2(complement(dist, x)))
def chf_inverse_chi_squared(dist, x):
    from ...distributions.complement import complement
    from ...distributions.inverse_chi_squared import cdf_inverse_chi_squared_complement
    return -_log(cdf_inverse_chi_squared_complement(complement(dist, x)))
def chf_inverse_gamma(dist, x):
    from ...distributions.complement import complement
    from ...distributions.inverse_gamma import cdf_inverse_gamma_complement
    return -_log(cdf_inverse_gamma_complement(complement(dist, x)))
def chf_inverse_gaussian(dist, x):
    from ...distributions.complement import complement
    from ...distributions.inverse_gaussian import cdf_inverse_gaussian_complement
    return -_log(cdf_inverse_gaussian_complement(complement(dist, x)))
def chf_kolmogorov_smirnov(dist, x):
    from ...distributions.complement import complement
    from ...distributions.kolmogorov_smirnov import cdf_kolmogorov_smirnov_complement
    return -_log(cdf_kolmogorov_smirnov_complement(complement(dist, x)))
def chf_landau(dist, x):
    from ...distributions.complement import complement
    from ...distributions.landau import cdf_landau_complement
    return -_log(cdf_landau_complement(complement(dist, x)))
def chf_laplace(dist, x):
    from ...distributions.complement import complement
    from ...distributions.laplace import cdf_laplace_complement
    return -_log(cdf_laplace_complement(complement(dist, x)))
def chf_logistic(dist, x):
    from ...distributions.complement import complement
    from ...distributions.logistic import cdf_logistic_complement
    return -_log(cdf_logistic_complement(complement(dist, x)))
def chf_lognormal(dist, x):
    from ...distributions.complement import complement
    from ...distributions.lognormal import cdf_lognormal_complement
    return -_log(cdf_lognormal_complement(complement(dist, x)))
def chf_mapairy(dist, x):
    from ...distributions.complement import complement
    from ...distributions.mapairy import cdf_mapairy_complement
    return -_log(cdf_mapairy_complement(complement(dist, x)))
def chf_negative_binomial(dist, x):
    from ...distributions.complement import complement
    from ...distributions.negative_binomial import cdf_negative_binomial_complement
    return -_log(cdf_negative_binomial_complement(complement(dist, x)))
def chf_non_central_beta(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_beta import cdf_non_central_beta_complement
    return -_log(cdf_non_central_beta_complement(complement(dist, x)))
def chf_non_central_chi_squared(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_chi_squared import cdf_non_central_chi_squared_complement
    return -_log(cdf_non_central_chi_squared_complement(complement(dist, x)))
def chf_non_central_f(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_f import cdf_non_central_f_complement
    return -_log(cdf_non_central_f_complement(complement(dist, x)))
def chf_non_central_t(dist, x):
    from ...distributions.complement import complement
    from ...distributions.non_central_t import cdf_non_central_t_complement
    return -_log(cdf_non_central_t_complement(complement(dist, x)))
def chf_normal(dist, x):
    from ...distributions.complement import complement
    from ...distributions.normal import cdf_normal_complement
    return -_log(cdf_normal_complement(complement(dist, x)))
def chf_pareto(dist, x):
    from ...distributions.complement import complement
    from ...distributions.pareto import cdf_pareto_complement
    return -_log(cdf_pareto_complement(complement(dist, x)))
def chf_poisson(dist, x):
    from ...distributions.complement import complement
    from ...distributions.poisson import cdf_poisson_complement
    return -_log(cdf_poisson_complement(complement(dist, x)))
def chf_rayleigh(dist, x):
    from ...distributions.complement import complement
    from ...distributions.rayleigh import cdf_rayleigh_complement
    return -_log(cdf_rayleigh_complement(complement(dist, x)))
def chf_saspoint5(dist, x):
    from ...distributions.complement import complement
    from ...distributions.saspoint5 import cdf_saspoint5_complement
    return -_log(cdf_saspoint5_complement(complement(dist, x)))
def chf_skew_normal(dist, x):
    from ...distributions.complement import complement
    from ...distributions.skew_normal import cdf_skew_normal_complement
    return -_log(cdf_skew_normal_complement(complement(dist, x)))
def chf_students_t(dist, x):
    from ...distributions.complement import complement
    from ...distributions.students_t import cdf_students_t_complement
    return -_log(cdf_students_t_complement(complement(dist, x)))
def chf_triangular(dist, x):
    from ...distributions.complement import complement
    from ...distributions.triangular import cdf_triangular_complement
    return -_log(cdf_triangular_complement(complement(dist, x)))
def chf_uniform(dist, x):
    from ...distributions.complement import complement
    from ...distributions.uniform import cdf_uniform_complement
    return -_log(cdf_uniform_complement(complement(dist, x)))
def chf_von_mises(dist, x):
    from ...distributions.complement import complement
    from ...distributions.von_mises import cdf_von_mises_complement
    return -_log(cdf_von_mises_complement(complement(dist, x)))
def chf_weibull(dist, x):
    from ...distributions.complement import complement
    from ...distributions.weibull import cdf_weibull_complement
    return -_log(cdf_weibull_complement(complement(dist, x)))
def logpdf_arcsine(dist, x):
    from ...distributions.arcsine import pdf_arcsine
    return _log(pdf_arcsine(dist, x))
def logpdf_bernoulli(dist, x):
    from ...distributions.bernoulli import pdf_bernoulli
    return _log(pdf_bernoulli(dist, x))
def logpdf_beta(dist, x):
    from ...distributions.beta import pdf_beta
    return _log(pdf_beta(dist, x))
def logpdf_binomial(dist, x):
    from ...distributions.binomial import pdf_binomial
    return _log(pdf_binomial(dist, x))
def logpdf_cauchy(dist, x):
    from ...distributions.cauchy import pdf_cauchy
    return _log(pdf_cauchy(dist, x))
def logpdf_chi_squared(dist, x):
    from ...distributions.chi_squared import pdf_chi_squared
    return _log(pdf_chi_squared(dist, x))
def logpdf_fisher_f(dist, x):
    from ...distributions.fisher_f import pdf_fisher_f
    return _log(pdf_fisher_f(dist, x))
def logpdf_geometric(dist, x):
    from ...distributions.geometric import pdf_geometric
    return _log(pdf_geometric(dist, x))
def logpdf_holtsmark(dist, x):
    from ...distributions.holtsmark import pdf_holtsmark
    return _log(pdf_holtsmark(dist, x))
def logpdf_hyperexponential(dist, x):
    from ...distributions.hyperexponential import pdf_hyperexponential
    return _log(pdf_hyperexponential(dist, x))
def logpdf_hypergeometric(dist, x):
    from ...distributions.hypergeometric import pdf_hypergeometric_2
    return _log(pdf_hypergeometric_2(dist, x))
def logpdf_inverse_chi_squared(dist, x):
    from ...distributions.inverse_chi_squared import pdf_inverse_chi_squared
    return _log(pdf_inverse_chi_squared(dist, x))
def logpdf_kolmogorov_smirnov(dist, x):
    from ...distributions.kolmogorov_smirnov import pdf_kolmogorov_smirnov
    return _log(pdf_kolmogorov_smirnov(dist, x))
def logpdf_landau(dist, x):
    from ...distributions.landau import pdf_landau
    return _log(pdf_landau(dist, x))
def logpdf_logistic(dist, x):
    from ...distributions.logistic import pdf_logistic
    return _log(pdf_logistic(dist, x))
def logpdf_lognormal(dist, x):
    from ...distributions.lognormal import pdf_lognormal
    return _log(pdf_lognormal(dist, x))
def logpdf_mapairy(dist, x):
    from ...distributions.mapairy import pdf_mapairy
    return _log(pdf_mapairy(dist, x))
def logpdf_negative_binomial(dist, x):
    from ...distributions.negative_binomial import pdf_negative_binomial
    return _log(pdf_negative_binomial(dist, x))
def logpdf_non_central_beta(dist, x):
    from ...distributions.non_central_beta import pdf_non_central_beta
    return _log(pdf_non_central_beta(dist, x))
def logpdf_non_central_chi_squared(dist, x):
    from ...distributions.non_central_chi_squared import pdf_non_central_chi_squared
    return _log(pdf_non_central_chi_squared(dist, x))
def logpdf_non_central_f(dist, x):
    from ...distributions.non_central_f import pdf_non_central_f
    return _log(pdf_non_central_f(dist, x))
def logpdf_non_central_t(dist, x):
    from ...distributions.non_central_t import pdf_non_central_t
    return _log(pdf_non_central_t(dist, x))
def logpdf_pareto(dist, x):
    from ...distributions.pareto import pdf_pareto
    return _log(pdf_pareto(dist, x))
def logpdf_saspoint5(dist, x):
    from ...distributions.saspoint5 import pdf_saspoint5
    return _log(pdf_saspoint5(dist, x))
def logpdf_skew_normal(dist, x):
    from ...distributions.skew_normal import pdf_skew_normal
    return _log(pdf_skew_normal(dist, x))
def logpdf_students_t(dist, x):
    from ...distributions.students_t import pdf_students_t
    return _log(pdf_students_t(dist, x))
def logpdf_triangular(dist, x):
    from ...distributions.triangular import pdf_triangular
    return _log(pdf_triangular(dist, x))
def logpdf_uniform(dist, x):
    from ...distributions.uniform import pdf_uniform
    return _log(pdf_uniform(dist, x))
def logpdf_von_mises(dist, x):
    from ...distributions.von_mises import pdf_von_mises
    return _log(pdf_von_mises(dist, x))
def logcdf_arcsine(dist, x):
    from ...distributions.arcsine import cdf_arcsine
    return _log(cdf_arcsine(dist, x))
def logcdf_bernoulli(dist, x):
    from ...distributions.bernoulli import cdf_bernoulli
    return _log(cdf_bernoulli(dist, x))
def logcdf_cauchy(dist, x):
    from ...distributions.cauchy import cdf_cauchy
    return _log(cdf_cauchy(dist, x))
def logcdf_holtsmark(dist, x):
    from ...distributions.holtsmark import cdf_holtsmark
    return _log(cdf_holtsmark(dist, x))
def logcdf_hyperexponential(dist, x):
    from ...distributions.hyperexponential import cdf_hyperexponential
    return _log(cdf_hyperexponential(dist, x))
def logcdf_hypergeometric(dist, x):
    from ...distributions.hypergeometric import cdf_hypergeometric_2
    return _log(cdf_hypergeometric_2(dist, x))
def logcdf_inverse_gaussian(dist, x):
    from ...distributions.inverse_gaussian import cdf_inverse_gaussian
    return _log(cdf_inverse_gaussian(dist, x))
def logcdf_kolmogorov_smirnov(dist, x):
    from ...distributions.kolmogorov_smirnov import cdf_kolmogorov_smirnov
    return _log(cdf_kolmogorov_smirnov(dist, x))
def logcdf_landau(dist, x):
    from ...distributions.landau import cdf_landau
    return _log(cdf_landau(dist, x))
def logcdf_lognormal(dist, x):
    from ...distributions.lognormal import cdf_lognormal
    return _log(cdf_lognormal(dist, x))
def logcdf_mapairy(dist, x):
    from ...distributions.mapairy import cdf_mapairy
    return _log(cdf_mapairy(dist, x))
def logcdf_non_central_beta(dist, x):
    from ...distributions.non_central_beta import cdf_non_central_beta
    return _log(cdf_non_central_beta(dist, x))
def logcdf_non_central_chi_squared(dist, x):
    from ...distributions.non_central_chi_squared import cdf_non_central_chi_squared
    return _log(cdf_non_central_chi_squared(dist, x))
def logcdf_non_central_f(dist, x):
    from ...distributions.non_central_f import cdf_non_central_f
    return _log(cdf_non_central_f(dist, x))
def logcdf_non_central_t(dist, x):
    from ...distributions.non_central_t import cdf_non_central_t
    return _log(cdf_non_central_t(dist, x))
def logcdf_normal(dist, x):
    from ...distributions.normal import cdf_normal
    return _log(cdf_normal(dist, x))
def logcdf_saspoint5(dist, x):
    from ...distributions.saspoint5 import cdf_saspoint5
    return _log(cdf_saspoint5(dist, x))
def logcdf_skew_normal(dist, x):
    from ...distributions.skew_normal import cdf_skew_normal
    return _log(cdf_skew_normal(dist, x))
def logcdf_triangular(dist, x):
    from ...distributions.triangular import cdf_triangular
    return _log(cdf_triangular(dist, x))
def logcdf_uniform(dist, x):
    from ...distributions.uniform import cdf_uniform
    return _log(cdf_uniform(dist, x))
def logcdf_von_mises(dist, x):
    from ...distributions.von_mises import cdf_von_mises
    return _log(cdf_von_mises(dist, x))
def median_bernoulli(d):
    from ...distributions.bernoulli import quantile_bernoulli
    return quantile_bernoulli(d, 0.5)
def median_beta(d):
    from ...distributions.beta import quantile_beta
    return quantile_beta(d, 0.5)
def median_chi_squared(d):
    from ...distributions.chi_squared import quantile_chi_squared
    return quantile_chi_squared(d, 0.5)
def median_fisher_f(d):
    from ...distributions.fisher_f import quantile_fisher_f
    return quantile_fisher_f(d, 0.5)
def median_gamma(d):
    from ...distributions.gamma import quantile_gamma
    return quantile_gamma(d, 0.5)
def median_geometric(d):
    from ...distributions.geometric import quantile_geometric
    return quantile_geometric(d, 0.5)
def median_hyperexponential(d):
    from ...distributions.hyperexponential import quantile_hyperexponential
    return quantile_hyperexponential(d, 0.5)
def median_hypergeometric(d):
    from ...distributions.hypergeometric import quantile_hypergeometric
    return quantile_hypergeometric(d, 0.5)
def median_inverse_chi_squared(d):
    from ...distributions.inverse_chi_squared import quantile_inverse_chi_squared
    return quantile_inverse_chi_squared(d, 0.5)
def median_inverse_gamma(d):
    from ...distributions.inverse_gamma import quantile_inverse_gamma
    return quantile_inverse_gamma(d, 0.5)
def median_inverse_gaussian(d):
    from ...distributions.inverse_gaussian import quantile_inverse_gaussian
    return quantile_inverse_gaussian(d, 0.5)
def median_negative_binomial(d):
    from ...distributions.negative_binomial import quantile_negative_binomial
    return quantile_negative_binomial(d, 0.5)
def median_non_central_beta(d):
    from ...distributions.non_central_beta import quantile_non_central_beta
    return quantile_non_central_beta(d, 0.5)
def median_non_central_chi_squared(d):
    from ...distributions.non_central_chi_squared import quantile_non_central_chi_squared
    return quantile_non_central_chi_squared(d, 0.5)
def median_non_central_f(d):
    from ...distributions.non_central_f import quantile_non_central_f
    return quantile_non_central_f(d, 0.5)
def median_non_central_t(d):
    from ...distributions.non_central_t import quantile_non_central_t
    return quantile_non_central_t(d, 0.5)
def median_poisson(d):
    from ...distributions.poisson import quantile_poisson
    return quantile_poisson(d, 0.5)
def median_skew_normal(d):
    from ...distributions.skew_normal import quantile_skew_normal
    return quantile_skew_normal(d, 0.5)
