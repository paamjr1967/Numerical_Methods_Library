// Complete problems solved with Boost.Math: the forms of the calculator.  MIT License.
//@ purpose | GAMS class | outputs | examples        and        //# help shown with the form
#include <boost/math/quadrature/tanh_sinh.hpp>
#include <boost/math/quadrature/exp_sinh.hpp>
#include <boost/math/quadrature/sinh_sinh.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/quadrature/gauss_hermite.hpp>
#include <boost/math/quadrature/trapezoidal.hpp>
#include <boost/math/quadrature/ooura_fourier_integrals.hpp>
#include <boost/math/quadrature/van_den_bos_unit_square.hpp>
#include <boost/math/quadrature/symplectic.hpp>
#include <boost/math/quadrature/wavelet_transforms.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/math/tools/cubic_roots.hpp>
#include <boost/math/tools/quartic_roots.hpp>
#include <boost/math/tools/polynomial_roots.hpp>
#include <boost/math/tools/polynomial.hpp>
#include <boost/math/tools/minima.hpp>
#include <boost/math/tools/fft.hpp>
#include <boost/math/tools/norms.hpp>
#include <boost/math/tools/cohen_acceleration.hpp>
#include <boost/math/tools/condition_numbers.hpp>
#include <boost/math/tools/simple_continued_fraction.hpp>
#include <boost/math/tools/centered_continued_fraction.hpp>
#include <boost/math/tools/luroth_expansion.hpp>
#include <boost/math/tools/engel_expansion.hpp>
#include <boost/math/special_functions/chebyshev_transform.hpp>

#include <boost/math/special_functions/daubechies_scaling.hpp>
#include <boost/math/special_functions/daubechies_wavelet.hpp>
#include <boost/math/special_functions/fourier_transform_daubechies.hpp>
#include <boost/math/differentiation/finite_difference.hpp>
#include <boost/math/differentiation/lanczos_smoothing.hpp>
#include <boost/math/interpolators/barycentric_rational.hpp>
#include <boost/math/interpolators/makima.hpp>
#include <boost/math/interpolators/pchip.hpp>
#include <boost/math/interpolators/cubic_hermite.hpp>
#include <boost/math/interpolators/quintic_hermite.hpp>
#include <boost/math/interpolators/septic_hermite.hpp>
#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <boost/math/interpolators/cardinal_quadratic_b_spline.hpp>
#include <boost/math/interpolators/cardinal_quintic_b_spline.hpp>
#include <boost/math/interpolators/cardinal_trigonometric.hpp>
#include <boost/math/interpolators/whittaker_shannon.hpp>
#include <boost/math/interpolators/bilinear_uniform.hpp>
#include <boost/math/interpolators/catmull_rom.hpp>
#include <boost/math/interpolators/bezier_polynomial.hpp>
#include <boost/math/interpolators/vector_barycentric_rational.hpp>
#include <boost/math/filters/daubechies.hpp>
#include <boost/math/optimization/differential_evolution.hpp>
#include <boost/math/optimization/jso.hpp>
#include <boost/math/optimization/random_search.hpp>
#include <boost/math/optimization/cma_es.hpp>
#include <boost/math/optimization/lbfgs.hpp>
#include <boost/math/optimization/nesterov.hpp>
#include <boost/math/optimization/gradient_descent.hpp>
#include <boost/math/optimization/minimizer.hpp>
#include <boost/math/statistics/univariate_statistics.hpp>
#include <boost/math/statistics/bivariate_statistics.hpp>
#include <boost/math/statistics/chatterjee_correlation.hpp>
#include <boost/math/statistics/linear_regression.hpp>
#include <boost/math/statistics/anderson_darling.hpp>
#include <boost/math/statistics/ljung_box.hpp>
#include <boost/math/statistics/runs_test.hpp>
#include <boost/math/statistics/signal_statistics.hpp>
#include <boost/math/statistics/t_test.hpp>
#include <boost/math/statistics/z_test.hpp>
#include <boost/math/distributions/find_location.hpp>
#include <boost/math/distributions/find_scale.hpp>
#include <boost/math/quaternion.hpp>
#include <boost/math/octonion.hpp>
#include <random>
#include <tuple>
namespace drv {
typedef std::function<double(double)> Fn; typedef std::function<double(double, double)> Fn2; typedef std::function<double(const Vec&)> FnV; typedef std::function<Vec(const Vec&)> FnVV; typedef std::complex<double> Cx; typedef std::function<Cx(Cx)> FnC; typedef std::vector<Cx> CVec;
const double nan_ = std::numeric_limits<double>::quiet_NaN();
inline bool given(double x) { return !std::isnan(x); }
inline void same(const Vec& a, const Vec& b) { if (a.size() != b.size()) throw std::domain_error("The tables must have the same number of values"); }
inline double midpoint(double a, double b) { return a + (b - a)/2; }
// ---------------------------------------------------------------- integrals
//@ Integral by double-exponential quadrature (tanh-sinh); limits may be infinite and the integrand may be singular at the limits | H2A1A1 | integral, error estimate, L1 norm, refinement levels | f(x) = ln(x)/sqrt(x); a = 0; b = 1; tolerance = 1e-9
//# Works for finite, half-infinite and infinite intervals: type inf or -inf as a limit.
std::tuple<double, double, double, int> boost_quad_tanh_sinh(Fn f, double a, double b, double tolerance) {
  boost::math::quadrature::tanh_sinh<double> q; double e, l; std::size_t n; double r = q.integrate(f, a, b, tolerance, &e, &l, &n); return std::make_tuple(r, e, l, int(n)); }
//@ Integral over a half-infinite interval by exp-sinh quadrature | H2A3A1 | integral, error estimate, L1 norm, refinement levels | f(x) = exp(-x)/sqrt(x); a = 0; b = inf; tolerance = 1e-9
std::tuple<double, double, double, int> boost_quad_exp_sinh(Fn f, double a, double b, double tolerance) {
  boost::math::quadrature::exp_sinh<double> q; double e, l; std::size_t n; double r = q.integrate(f, a, b, tolerance, &e, &l, &n); return std::make_tuple(r, e, l, int(n)); }
//@ Integral from minus infinity to infinity by sinh-sinh quadrature | H2A4A1 | integral, error estimate, L1 norm, refinement levels | f(x) = exp(-x^2); tolerance = 1e-9
std::tuple<double, double, double, int> boost_quad_sinh_sinh(Fn f, double tolerance) {
  boost::math::quadrature::sinh_sinh<double> q; double e, l; std::size_t n; double r = q.integrate(f, tolerance, &e, &l, &n); return std::make_tuple(r, e, l, int(n)); }
//@ Integral by a Gauss-Legendre rule with a fixed number of points | H2A1A2 | integral, L1 norm | f(x) = x*exp(-x); a = 0; b = 2; points = 20 of 7, 10, 15, 20, 25, 30
//# The limits may be infinite.
std::tuple<double, double> boost_quad_gauss(Fn f, double a, double b, int points) {
  double l = 0, r = 0; using namespace boost::math::quadrature;
  switch (points) { case 0: r = gauss<double, 7>::integrate(f, a, b, &l); break; case 1: r = gauss<double, 10>::integrate(f, a, b, &l); break; case 2: r = gauss<double, 15>::integrate(f, a, b, &l); break;
    case 3: r = gauss<double, 20>::integrate(f, a, b, &l); break; case 4: r = gauss<double, 25>::integrate(f, a, b, &l); break; default: r = gauss<double, 30>::integrate(f, a, b, &l); }
  return std::make_tuple(r, l); }
//@ Integral by adaptive Gauss-Kronrod quadrature; limits may be infinite | H2A1A1 | integral, error estimate, L1 norm | f(x) = exp(-x^2/2); a = 0; b = inf; points = 31 of 15, 21, 31, 41, 51, 61; max_depth = 15; tolerance = 1e-10
std::tuple<double, double, double> boost_quad_gauss_kronrod(Fn f, double a, double b, int points, unsigned max_depth, double tolerance) {
  double e = 0, l = 0, r = 0; using namespace boost::math::quadrature;
  switch (points) { case 0: r = gauss_kronrod<double, 15>::integrate(f, a, b, max_depth, tolerance, &e, &l); break; case 1: r = gauss_kronrod<double, 21>::integrate(f, a, b, max_depth, tolerance, &e, &l); break; case 2: r = gauss_kronrod<double, 31>::integrate(f, a, b, max_depth, tolerance, &e, &l); break;
    case 3: r = gauss_kronrod<double, 41>::integrate(f, a, b, max_depth, tolerance, &e, &l); break; case 4: r = gauss_kronrod<double, 51>::integrate(f, a, b, max_depth, tolerance, &e, &l); break; default: r = gauss_kronrod<double, 61>::integrate(f, a, b, max_depth, tolerance, &e, &l); }
  return std::make_tuple(r, e, l); }
//@ Integral of a complex function along a straight line from z0 to z1 (adaptive Gauss-Kronrod) | H2A2A1 | integral, error estimate | f(z) = exp(1i*z)/z; z0 = 1; z1 = 1+2i; max_depth = 15; tolerance = 1e-10
//# Write the imaginary unit as 1i. A closed path is the sum of its segments.
std::tuple<Cx, double> boost_quad_complex_line(FnC f, Cx z0, Cx z1, unsigned max_depth, double tolerance) {
  double e = 0; Cx d = z1 - z0; auto g = [&](double t) { return f(z0 + d*t)*d; }; Cx r = boost::math::quadrature::gauss_kronrod<double, 31>::integrate(g, 0.0, 1.0, max_depth, tolerance, &e); return std::make_tuple(r, e); }
//@ Integral of f(x) exp(-x^2) from minus infinity to infinity by Gauss-Hermite quadrature | H2A4A2 | integral, L1 norm | f(x) = cos(x); points = 20 of 5, 10, 20, 40, 80
//# Type only f(x); the weight exp(-x^2) is included in the rule.
std::tuple<double, double> boost_quad_gauss_hermite(Fn f, int points) {
  double l = 0, r = 0; using namespace boost::math::quadrature;
  switch (points) { case 0: r = gauss_hermite<double, 5>::integrate(f, &l); break; case 1: r = gauss_hermite<double, 10>::integrate(f, &l); break; case 2: r = gauss_hermite<double, 20>::integrate(f, &l); break; case 3: r = gauss_hermite<double, 40>::integrate(f, &l); break; default: r = gauss_hermite<double, 80>::integrate(f, &l); }
  return std::make_tuple(r, l); }
//@ Integral by the adaptive trapezoidal rule, very efficient for periodic functions | H2A1A1 | integral, error estimate, L1 norm | f(x) = 1/(5 - 4*cos(x)); a = 0; b = 2*pi; tolerance = 1e-10; max_refinements = 12
std::tuple<double, double, double> boost_quad_trapezoidal(Fn f, double a, double b, double tolerance, unsigned max_refinements) { double e = 0, l = 0; double r = boost::math::quadrature::trapezoidal(f, a, b, tolerance, std::size_t(max_refinements), &e, &l); return std::make_tuple(r, e, l); }
//@ Fourier integral from 0 to infinity of f(x) sin(omega x) or f(x) cos(omega x) (Ooura and Mori) | H2A3A1 | integral, relative error estimate | f(x) = 1/x; omega = 1; kind = sine of sine, cosine; tolerance = 1e-9
std::tuple<double, double> boost_quad_ooura_fourier(Fn f, double omega, int kind, double tolerance) {
  std::pair<double, double> r; if (kind == 0) { boost::math::quadrature::ooura_fourier_sin<double> q(tolerance); r = q.integrate(f, omega); } else { boost::math::quadrature::ooura_fourier_cos<double> q(tolerance); r = q.integrate(f, omega); }
  return std::make_tuple(r.first, r.second); }
//@ Double integral of f(x, y) over a rectangle (van den Bos rules) | H2B | integral, error estimate, L1 norm, evaluations | f(x, y) = exp(-x*y); a = 0; b = 1; c = 0; d = 1; tolerance = 1e-8
//# x goes from a to b and y goes from c to d. The rectangle is mapped to the unit square.
std::tuple<double, double, double, int> boost_quad_rectangle(Fn2 f, double a, double b, double c, double d, double tolerance) {
  double e = 0, l = 0, A = (b - a)*(d - c); std::size_t n = 0; auto g = [&](double x, double y) { return f(a + (b - a)*x, c + (d - c)*y); }; double r = boost::math::quadrature::van_den_bos_unit_square(g, tolerance, &e, &l, &n); return std::make_tuple(r*A, e*std::abs(A), l*std::abs(A), int(n)); }
template <unsigned p> double wavelet_transform_p(Fn f, double s, double t) { boost::math::quadrature::daubechies_wavelet_transform<Fn, double, p> w(f, 8); return w(s, t); }
//@ Wavelet transform of a function with a Daubechies wavelet, at one scale and one position | J3 | transform | f(x) = exp(-x^2); scale = 0.7; position = 0.2; vanishing_moments = 4 of 2, 3, 4, 5, 6, 8
double boost_wavelet_transform(Fn f, double scale, double position, int vanishing_moments) {
  switch (vanishing_moments) { case 0: return wavelet_transform_p<2>(f, scale, position); case 1: return wavelet_transform_p<3>(f, scale, position); case 2: return wavelet_transform_p<4>(f, scale, position); case 3: return wavelet_transform_p<5>(f, scale, position); case 4: return wavelet_transform_p<6>(f, scale, position); default: return wavelet_transform_p<8>(f, scale, position); } }
// ---------------------------------------------------------------- roots
//@ Root of f(x) = 0 inside an interval where f changes sign | F1B | root, f(root), interval start, interval end, iterations | f(x) = cos(x) - x; a = 0; b = 1; method = TOMS 748 of TOMS 748, bisection; bits = 50; max_iterations = 200
std::tuple<double, double, double, double, int> boost_root_bracket(Fn f, double a, double b, int method, int bits, unsigned max_iterations) {
  boost::math::tools::eps_tolerance<double> tol(bits); std::uintmax_t n = max_iterations; std::pair<double, double> r = method == 0 ? boost::math::tools::toms748_solve(f, a, b, tol, n) : boost::math::tools::bisect(f, a, b, tol, n);
  double x = midpoint(r.first, r.second); return std::make_tuple(x, f(x), r.first, r.second, int(n)); }
//@ Root of a monotonic function from a single guess: the interval is found automatically (TOMS 748) | F1B | root, f(root), interval start, interval end, iterations | f(x) = x^3 - 30; guess = 1; factor = 2; rising = yes of no, yes; bits = 50; max_iterations = 200
//# The root must have the same sign as the guess. Choose yes when f increases with x.
std::tuple<double, double, double, double, int> boost_root_guess(Fn f, double guess, double factor, int rising, int bits, unsigned max_iterations) {
  boost::math::tools::eps_tolerance<double> tol(bits); std::uintmax_t n = max_iterations; std::pair<double, double> r = boost::math::tools::bracket_and_solve_root(f, guess, factor, rising == 1, tol, n); double x = midpoint(r.first, r.second); return std::make_tuple(x, f(x), r.first, r.second, int(n)); }
inline double slope(const Fn& f, double x) { double e; return boost::math::differentiation::finite_difference_derivative<Fn, double, 6>(f, x, &e); }
//@ Root of f(x) = 0 with derivatives (Newton-Raphson, Halley, Schroder) | F1A | root, f(root), iterations | f(x) = x^3 - 30; ?df(x) = 3*x^2; ?d2f(x) = 6*x; guess = 3; min = 0; max = 30; method = Halley of Newton-Raphson, Halley, Schroder; bits = 40; max_iterations = 100
//# The derivatives may be left empty; they are then computed numerically.
std::tuple<double, double, int> boost_root_derivatives(Fn f, Fn df, Fn d2f, double guess, double min, double max, int method, int bits, unsigned max_iterations) {
  Fn g1 = df, g2 = d2f; if (!g1) g1 = [&](double x) { return slope(f, x); }; if (!g2) g2 = [&](double x) { return slope(g1, x); };
  std::uintmax_t n = max_iterations; double x; auto h = [&](double t) { return std::make_tuple(f(t), g1(t), g2(t)); };
  if (method == 0) x = boost::math::tools::newton_raphson_iterate([&](double t) { return std::make_pair(f(t), g1(t)); }, guess, min, max, bits, n); else if (method == 1) x = boost::math::tools::halley_iterate(h, guess, min, max, bits, n); else x = boost::math::tools::schroder_iterate(h, guess, min, max, bits, n);
  return std::make_tuple(x, f(x), int(n)); }
//@ Root of a complex function by the Newton method | F1A | root, f(root) | f(z) = z^3 - 1; df(z) = 3*z^2; guess = -1+1i; max_iterations = 100
std::tuple<Cx, Cx> boost_root_complex_newton(FnC f, FnC df, Cx guess, int max_iterations) { Cx z = boost::math::tools::complex_newton([&](Cx t) { return std::make_pair(f(t), df(t)); }, guess, max_iterations); return std::make_tuple(z, f(z)); }
//@ Real roots of a x^2 + b x + c, without cancellation | F1A1A | x1, x2 | a = 1; b = -1e8; c = 1
std::tuple<double, double> boost_quadratic_roots(double a, double b, double c) { std::pair<double, double> r = boost::math::tools::quadratic_roots(a, b, c); return std::make_tuple(r.first, r.second); }
//@ Real roots of a x^3 + b x^2 + c x + d | F1A1A | roots, condition numbers | a = 1; b = -6; c = 11; d = -6
std::tuple<Vec, Vec> boost_cubic_roots(double a, double b, double c, double d) { std::array<double, 3> r = boost::math::tools::cubic_roots(a, b, c, d); Vec v, k; for (double x : r) if (given(x)) { v.push_back(x); k.push_back(boost::math::tools::cubic_root_condition_number(a, b, c, d, x)); } return std::make_tuple(v, k); }
//@ Real roots of a x^4 + b x^3 + c x^2 + d x + e | F1A1A | roots | a = 1; b = -10; c = 35; d = -50; e = 24
Vec boost_quartic_roots(double a, double b, double c, double d, double e) { std::array<double, 4> r = boost::math::tools::quartic_roots(a, b, c, d, e); Vec v; for (double x : r) if (given(x)) v.push_back(x); return v; }
inline Vec trim(Vec c) { while (!c.empty() && c.back() == 0) c.pop_back(); return c; }
//@ All roots of a polynomial, real and complex | F1A1A | roots, residuals | coefficients = -120, 274, -225, 85, -15, 1
//# Coefficients in increasing order of power: c0, c1, c2, ...
std::tuple<CVec, Vec> boost_polynomial_roots(Vec coefficients) { Vec c = trim(coefficients); CVec r; for (auto z : boost::math::tools::polynomial_roots(c)) r.push_back(Cx(z)); Vec e; for (Cx z : r) { Cx s = 0; for (std::size_t i = c.size(); i-- > 0;) s = s*z + c[i]; e.push_back(std::abs(s)); } return std::make_tuple(r, e); }
//@ Local minimum of f(x) inside an interval (Brent's method) | G1A1 | minimum at x, minimum value, iterations | f(x) = (x + 3)*(x - 1)^2; a = -4; b = 4/3; bits = 26; max_iterations = 200
std::tuple<double, double, int> boost_minimum_brent(Fn f, double a, double b, int bits, unsigned max_iterations) { std::uintmax_t n = max_iterations; std::pair<double, double> r = boost::math::tools::brent_find_minima(f, a, b, bits, n); return std::make_tuple(r.first, r.second, int(n)); }
// ---------------------------------------------------------------- global and gradient optimization
//@ Global minimum of a function of several variables inside a box (stochastic methods) | G1B1 | minimum value, position, evaluations | f(x[]) = 20 + x[1]^2 + x[2]^2 - 10*(cos(2*pi*x[1]) + cos(2*pi*x[2])); lower = -5, -5; upper = 5, 5; ?initial_guess = ; method = differential evolution of differential evolution, jSO, CMA-ES, random search; population = 40; generations = 100; seed = 12345
//# One line per variable in the tables of limits. Population 0 selects the automatic size. The random search makes population x generations evaluations.
std::tuple<double, Vec, int> boost_minimum_global(FnV f, Vec lower, Vec upper, Vec initial_guess, int method, unsigned population, unsigned generations, unsigned seed) {
  same(lower, upper); namespace O = boost::math::optimization; std::mt19937_64 gen(seed); int calls = 0; Vec x, guess = initial_guess; auto g = [&](Vec const& t) { ++calls; return f(t); };
  if (!guess.empty()) same(guess, lower);
  if (method == 0) { O::differential_evolution_parameters<Vec> p; p.lower_bounds = lower; p.upper_bounds = upper; if (population) p.NP = population; p.max_generations = generations; p.threads = 1; if (!guess.empty()) p.initial_guess = &guess; x = O::differential_evolution(g, p, gen); }
  else if (method == 1) { O::jso_parameters<Vec> p; p.lower_bounds = lower; p.upper_bounds = upper; p.initial_population_size = population; p.max_function_evaluations = std::size_t(population ? population : 40)*generations; p.threads = 1; if (!guess.empty()) p.initial_guess = &guess; x = O::jso(g, p, gen); }
  else if (method == 2) { O::cma_es_parameters<Vec> p; p.lower_bounds = lower; p.upper_bounds = upper; p.population_size = population; p.max_generations = generations; if (!guess.empty()) p.initial_guess = &guess; x = O::cma_es(g, p, gen); }
  else { O::random_search_parameters<Vec> p; p.lower_bounds = lower; p.upper_bounds = upper; p.max_function_calls = std::size_t(population ? population : 40)*generations; p.threads = 1; if (!guess.empty()) p.initial_guess = &guess; x = O::random_search(g, p, gen); }
  return std::make_tuple(f(x), x, calls); }
struct ObjEval { template <class F> double operator()(F& f, Vec& x) { return f(x); } };
struct GradEval { FnVV g; template <class F, class E> void operator()(F& f, Vec& x, E& ev, double& v, Vec& r) { v = ev(f, x);
    if (g) { r = g(x); return; }
    r.resize(x.size()); for (std::size_t i = 0; i < x.size(); ++i) { double keep = x[i]; Fn h = [&](double t) { x[i] = t; return double(f(x)); }; r[i] = slope(h, keep); x[i] = keep; } } };
struct Start { void operator()(Vec&) const {} };
//@ Local minimum of a function of several variables with the gradient (L-BFGS, Nesterov, gradient descent) | G1B2 | minimum value, position, gradient, iterations, converged | f(x[]) = (1 - x[1])^2 + 100*(x[2] - x[1]^2)^2; ?gradient(x[]; g[]) = ; start = -1.2, 1; method = L-BFGS of L-BFGS, Nesterov accelerated gradient, gradient descent; learning_rate = 0.001; momentum = 0.9; tolerance = 1e-6; max_iterations = 2000
//# The gradient may be left empty; it is then computed numerically. The learning rate and the momentum are not used by L-BFGS.
std::tuple<double, Vec, Vec, int, bool> boost_minimum_gradient(FnV f, FnVV gradient, Vec start, int method, double learning_rate, double momentum, double tolerance, unsigned max_iterations) {
  namespace O = boost::math::optimization; Vec x = start; FnV F = f; GradEval ge; ge.g = gradient; O::gradient_norm_convergence_policy<double> conv(tolerance); O::max_iter_termination_policy term(max_iterations); O::optimization_result<double> r; ObjEval oe;
  if (method == 0) { auto o = O::make_lbfgs(FnV(F), x, std::size_t(10), Start{}, ObjEval{}, GradEval{ge}, O::strong_wolfe_line_search_policy<double>{}); r = O::minimize(o, O::unconstrained_policy<Vec>{}, conv, term, false); }
  else if (method == 1) { auto o = O::make_nag(FnV(F), x, learning_rate, momentum, Start{}, ObjEval{}, GradEval{ge}); r = O::minimize(o, O::unconstrained_policy<Vec>{}, conv, term, false); }
  else { auto o = O::make_gradient_descent(FnV(F), x, learning_rate, Start{}, ObjEval{}, GradEval{ge}); r = O::minimize(o, O::unconstrained_policy<Vec>{}, conv, term, false); }
  double v; Vec g; ge(F, x, oe, v, g); return std::make_tuple(v, x, g, int(r.num_iter), r.converged); }
// ---------------------------------------------------------------- derivatives
//@ Derivative of f(x) by finite differences, with an error estimate | H1 | derivative, error estimate | f(x) = exp(x)*sin(x); x = 1.5; order = 6 of 1, 2, 4, 6, 8
std::tuple<double, double> boost_derivative(Fn f, double x, int order) { double e = 0, r; namespace D = boost::math::differentiation;
  switch (order) { case 0: r = D::finite_difference_derivative<Fn, double, 1>(f, x, &e); break; case 1: r = D::finite_difference_derivative<Fn, double, 2>(f, x, &e); break; case 2: r = D::finite_difference_derivative<Fn, double, 4>(f, x, &e); break; case 3: r = D::finite_difference_derivative<Fn, double, 6>(f, x, &e); break; default: r = D::finite_difference_derivative<Fn, double, 8>(f, x, &e); }
  return std::make_tuple(r, e); }
//@ Derivative of an analytic function by the complex step method, exact to the last digits | H1 | derivative | f(z) = exp(z)*sin(z); x = 1.5
double boost_derivative_complex_step(FnC f, double x) { return boost::math::differentiation::complex_step_derivative(f, x); }
//@ Derivatives of noisy data with equal spacing (Lanczos smoothing filter) | H1 | derivatives | values = 0, 0.01, 0.04, 0.09, 0.16, 0.25, 0.36, 0.49, 0.64, 0.81, 1.0, 1.21, 1.44; spacing = 0.1; points = 4; degree = 2; derivative = first of first, second
//# points is the number of neighbours used on each side; degree is the degree of the local polynomial. At least 2 points + 1 values are needed.
Vec boost_derivative_smoothing(Vec values, double spacing, unsigned points, unsigned degree, int derivative) {
  if (values.size() < 2*std::size_t(points) + 1) throw std::domain_error("At least 2 points + 1 values are needed");
  if (derivative == 0) { boost::math::differentiation::discrete_lanczos_derivative<double, 1> d(spacing, points, degree); return d(values); } boost::math::differentiation::discrete_lanczos_derivative<double, 2> d(spacing, points, degree); return d(values); }
// ---------------------------------------------------------------- Hamiltonian systems
//@ Hamiltonian system integrated with a symplectic method: energy stays bounded | I1A1A | solution[t, p, q] | dHdp(p[]; v[]) = v[1] = p[1]; dHdq(q[]; g[]) = g[1] = sin(q[1]); p0 = 0; q0 = 1.5; time_step = 0.1; steps = 200; method = sixth order Yoshida of sixth order Yoshida, fourth order Yoshida, second order leapfrog, SRKN order 6 (6 stages), SRKN order 6 (11 stages)
//# H(p, q) = T(p) + V(q). Type dH/dp as v[1], v[2], ... in terms of p and dH/dq as g[1], g[2], ... in terms of q.
Rows boost_hamiltonian(FnVV dHdp, FnVV dHdq, Vec p0, Vec q0, double time_step, unsigned steps, int method) {
  same(p0, q0); auto r = boost::math::quadrature::integrate_hamiltonian(p0, q0, time_step, steps, dHdp, dHdq, static_cast<boost::math::quadrature::available_methods>(method));
  Rows t; for (std::size_t i = 0; i < r.first.size(); ++i) { Vec w; w.push_back(double(i)*time_step); for (double x : r.first[i]) w.push_back(x); for (double x : r.second[i]) w.push_back(x); t.push_back(w); } return t; }
// ---------------------------------------------------------------- interpolation
template <class V, class D> std::tuple<Rows, Rows> sample(V value, D deriv, const Vec& at, double a, double b, unsigned n) {
  Rows p, c; for (double x : at) { Vec r; r.push_back(x); r.push_back(value(x)); r.push_back(deriv(x)); p.push_back(r); }
  for (unsigned i = 0; n > 0 && i <= n; ++i) { double x = i == n ? b : a + (b - a)*i/n; Vec r; r.push_back(x); r.push_back(value(x)); r.push_back(deriv(x)); c.push_back(r); } return std::make_tuple(p, c); }
//@ Interpolation of data with any spacing: makima, pchip or barycentric rational | E1A | at the requested points[x, y, dy/dx], curve[x, y, dy/dx] | x = 0, 1, 2.5, 3.6, 5, 7, 8.1, 10; y = 0, 0.84, 0.6, -0.44, -0.96, 0.66, 0.97, -0.54; ?at = 0.5, 4.2, 9; method = makima of makima, pchip, barycentric rational; order = 3; ?left_slope = ; ?right_slope = ; curve_points = 100
//# x must increase. The order is used by the barycentric rational method; the slopes at the ends are used by makima and pchip and may be left empty.
std::tuple<Rows, Rows> boost_interpolate(Vec x, Vec y, Vec at, int method, unsigned order, double left_slope, double right_slope, unsigned curve_points) {
  same(x, y); double a = x.front(), b = x.back(); Vec u = x, v = y;
  if (method == 0) { boost::math::interpolators::makima<Vec> s(std::move(u), std::move(v), left_slope, right_slope); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  if (method == 1) { boost::math::interpolators::pchip<Vec> s(std::move(u), std::move(v), left_slope, right_slope); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  boost::math::interpolators::barycentric_rational<double> s(x.data(), y.data(), x.size(), order); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
//@ Interpolation of values with equal spacing: B-splines, trigonometric or Whittaker-Shannon | E1A | at the requested points[x, y, dy/dx], curve[x, y, dy/dx] | y = 0, 0.479, 0.841, 0.997, 0.909, 0.598, 0.141, -0.351, -0.757; start = 0; step = 0.5; ?at = 0.3, 1.7; method = cubic B-spline of cubic B-spline, quadratic B-spline, quintic B-spline, trigonometric, Whittaker-Shannon; ?left_slope = ; ?right_slope = ; curve_points = 100
//# The abscissas are start, start + step, start + 2 step, ... The trigonometric method is meant for one period of a periodic function, the Whittaker-Shannon method for functions that vanish at the ends.
std::tuple<Rows, Rows> boost_interpolate_uniform(Vec y, double start, double step, Vec at, int method, double left_slope, double right_slope, unsigned curve_points) {
  if (y.size() < 2) throw std::domain_error("At least two values are needed"); double a = start, b = start + step*double(y.size() - 1); Vec v = y; namespace I = boost::math::interpolators;
  if (method == 0) { I::cardinal_cubic_b_spline<double> s(y.data(), y.size(), start, step, left_slope, right_slope); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  if (method == 1) { I::cardinal_quadratic_b_spline<double> s(y, start, step, left_slope, right_slope); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  if (method == 2) { I::cardinal_quintic_b_spline<double> s(y, start, step); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  if (method == 3) { I::cardinal_trigonometric<Vec> s(y, start, step); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  I::whittaker_shannon<Vec> s(std::move(v), start, step); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
//@ Hermite interpolation of values and derivatives (cubic, quintic or septic) | E1A | at the requested points[x, y, dy/dx], curve[x, y, dy/dx] | x = 0, 1, 2, 3; y = 0, 0.841471, 0.909297, 0.14112; dy = 1, 0.540302, -0.416147, -0.989992; ?d2y = ; ?d3y = ; ?at = 0.5, 1.5; curve_points = 100
//# With dy only the interpolation is cubic; with d2y it is quintic; with d2y and d3y it is septic.
std::tuple<Rows, Rows> boost_interpolate_hermite(Vec x, Vec y, Vec dy, Vec d2y, Vec d3y, Vec at, unsigned curve_points) {
  same(x, y); same(x, dy); double a = x.front(), b = x.back(); namespace I = boost::math::interpolators; Vec p = x, q = y, r = dy, s2 = d2y, s3 = d3y;
  if (d2y.empty()) { I::cubic_hermite<Vec> s(std::move(p), std::move(q), std::move(r)); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  same(x, d2y); if (d3y.empty()) { I::quintic_hermite<Vec> s(std::move(p), std::move(q), std::move(r), std::move(s2)); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
  same(x, d3y); I::septic_hermite<Vec> s(std::move(p), std::move(q), std::move(r), std::move(s2), std::move(s3)); return sample([&](double t) { return s(t); }, [&](double t) { return s.prime(t); }, at, a, b, curve_points); }
//@ Smooth curve through (or controlled by) points of the plane or of space | E1A | curve[t, x, y, z], tangent[t, dx/dt, dy/dt, dz/dt] | points = 0, 0; 1, 2; 3, 3; 4, 1; 6, 0; method = Catmull-Rom of Catmull-Rom, Bezier, barycentric rational; closed = no of no, yes; curve_points = 100
//# Each row holds x and y, or x, y and z. Catmull-Rom and barycentric rational curves pass through all the points; a Bezier curve passes through the first and the last. Only Catmull-Rom curves can be closed.
std::tuple<Rows, Rows> boost_curve_through_points(Rows points, int method, int closed, unsigned curve_points) {
  typedef std::array<double, 3> P3; std::vector<P3> p; for (auto& r : points) { if (r.size() != 2 && r.size() != 3) throw std::domain_error("Each point needs two or three coordinates"); P3 q{r[0], r[1], r.size() == 3 ? r[2] : 0.0}; p.push_back(q); }
  if (p.size() < 4) throw std::domain_error("At least four points are needed"); if (curve_points < 1) curve_points = 1; Rows a, b; auto put = [&](double t, const P3& x, const P3& d) { Vec u{t, x[0], x[1], x[2]}, v{t, d[0], d[1], d[2]}; a.push_back(u); b.push_back(v); };
  if (method == 0) { boost::math::catmull_rom<P3> c(std::move(p), closed == 1); double m = c.max_parameter(); for (unsigned i = 0; i <= curve_points; ++i) { double t = i == curve_points ? m : m*i/curve_points; put(t, c(t), c.prime(closed == 1 && i == curve_points ? 0.0 : t)); } }      // the end of a closed curve is its start
  else if (method == 1) { boost::math::interpolators::bezier_polynomial<std::vector<P3>> c(std::move(p)); for (unsigned i = 0; i <= curve_points; ++i) { double t = double(i)/curve_points; put(t, c(t), c.prime(t)); } }
  else { Vec s; for (std::size_t i = 0; i < p.size(); ++i) s.push_back(double(i)); double m = s.back(); boost::math::interpolators::vector_barycentric_rational<Vec, std::vector<P3>> c(std::move(s), std::move(p), 3); for (unsigned i = 0; i <= curve_points; ++i) { double t = i == curve_points ? m : m*i/curve_points; P3 x, d; c.eval_with_prime(x, d, t); put(t, x, d); } }
  return std::make_tuple(a, b); }
//@ Bilinear interpolation of a table z(x, y) with equal spacing | E2A | z[x, y, z] | z = 1, 2, 3; 2, 4, 6; 3, 6, 9; x0 = 0; dx = 1; y0 = 0; dy = 1; points = 0.5, 0.5; 1.2, 1.7
//# Each row of z has a constant y; the first row is y = y0 and the first column is x = x0. Each row of points holds x and y.
Rows boost_interpolate_bilinear(Rows z, double x0, double dx, double y0, double dy, Rows points) { Vec f; for (auto& r : z) for (double v : r) f.push_back(v); std::size_t nr = z.size(), nc = z[0].size(); boost::math::interpolators::bilinear_uniform<Vec> s(std::move(f), nr, nc, dx, dy, x0, y0);
  Rows o; for (auto& p : points) { if (p.size() != 2) throw std::domain_error("Each point needs x and y"); Vec r = p; r.push_back(s(p[0], p[1])); o.push_back(r); } return o; }
// ---------------------------------------------------------------- polynomials and series
typedef boost::math::tools::polynomial<double> Poly;
inline Poly poly(Vec c) { return Poly(std::move(c)); }
//@ Operations with two polynomials A(x) and B(x) | C3 | coefficients, remainder | A = 6, -5, 1; ?B = -2, 1; operation = quotient A/B of A + B, A - B, A x B, quotient A/B, derivative of A, integral of A, power of A, A(B(x)); power = 2
//# Coefficients in increasing order of power: c0, c1, c2, ...
std::tuple<Vec, Vec> boost_polynomial(Vec A, Vec B, int operation, int power) {
  Poly a = poly(A), b = poly(B), r; Vec rem;
  switch (operation) { case 0: r = a + b; break; case 1: r = a - b; break; case 2: r = a*b; break; case 3: { if (b.size() == 0) throw std::domain_error("The divisor is zero"); auto q = boost::math::tools::quotient_remainder(a, b); r = q.first; rem = q.second.data(); if (rem.empty()) rem.push_back(0); break; }
    case 4: r = a.prime(); break; case 5: r = a.integrate(); break; case 6: if (power < 0) throw std::domain_error("The power cannot be negative"); r = boost::math::tools::pow(a, power); break;
    default: { for (std::size_t i = a.size(); i-- > 0;) { r = r*b; Vec c{a[i]}; r = r + poly(c); } } }
  Vec v = r.data(); if (v.empty()) v.push_back(0); return std::make_tuple(v, rem); }
//@ Values of a polynomial or of a rational function P(x)/Q(x) | C3 | values[x, value] | P = 1, 0, -0.5; ?Q = 1, 1; x = 0, 0.5, 1, 2
Rows boost_polynomial_values(Vec P, Vec Q, Vec x) { Rows o; for (double t : x) { double a = boost::math::tools::evaluate_polynomial(P.data(), t, P.size()); if (!Q.empty()) a /= boost::math::tools::evaluate_polynomial(Q.data(), t, Q.size()); Vec r{t, a}; o.push_back(r); } return o; }
//@ Chebyshev approximation of a function: coefficients, integral, values and derivative | K1 | coefficients, integral, curve[x, y, dy/dx] | f(x) = exp(-x)*sin(3*x); a = 0; b = 3; tolerance = 1e-12; curve_points = 100
std::tuple<Vec, double, Rows> boost_chebyshev_transform(Fn f, double a, double b, double tolerance, unsigned curve_points) {
  boost::math::chebyshev_transform<double> c(f, a, b, tolerance); std::tuple<Rows, Rows> t = sample([&](double x) { return c(x); }, [&](double x) { return c.prime(x); }, Vec(), a, b, curve_points); return std::make_tuple(c.coefficients(), c.integrate(), std::get<1>(t)); }
//@ Value of a Chebyshev series c0/2 + c1 T1(x) + c2 T2(x) + ... on the interval from a to b | C3A2 | value | c = 2.5, -1.2, 0.3, 0.05; a = -1; b = 1; x = 0.4
double boost_chebyshev_series(Vec c, double a, double b, double x) { return boost::math::chebyshev_clenshaw_recurrence(c.data(), c.size(), a, b, x); }
//@ Zeros of the Legendre polynomial P_n(x) that are not negative | C9 | zeros | n = 7
Vec boost_legendre_p_zeros(int n) { return boost::math::legendre_p_zeros<double>(n); }
//@ Legendre-Stieltjes polynomial: value, derivative, norm and zeros | C9 | value, derivative, squared norm, zeros | m = 6; x = 0.3
std::tuple<double, double, double, Vec> boost_legendre_stieltjes(unsigned m, double x) { boost::math::legendre_stieltjes<double> e(m); return std::make_tuple(e(x), e.prime(x), e.norm_sq(), e.zeros()); }
//@ Generalized hypergeometric function pFq(a; b; z) | C11 | value, error estimate | ?a = 0.5, 1.5; ?b = 2, 2.5; z = 0.7
std::tuple<double, double> boost_hypergeometric_pfq(Vec a, Vec b, double z) { double e = 0; double r = boost::math::hypergeometric_pFq(a, b, z, &e); return std::make_tuple(r, e); }
//@ Sum of an infinite series from its general term | A7 | sum, terms used | term(n) = 1/factorial(n); first = 0; kind = general of general, alternating (Cohen acceleration); max_terms = 100000
//# For alternating series type the term without the sign; the sum is t(0) - t(1) + t(2) - ... The general sum stops when a term no longer changes it, so slowly convergent series need the alternating method or another formula.
std::tuple<double, int> boost_series(Fn term, int first, int kind, unsigned max_terms) {
  int k = first; auto g = [&]() { return term(double(k++)); }; if (kind == 1) { double s = boost::math::tools::cohen_acceleration(g); return std::make_tuple(s, k - first); }
  struct G { typedef double result_type; const Fn& f; int n; double operator()() { return f(double(n++)); } }; G h{term, first}; std::uintmax_t m = max_terms; double s = boost::math::tools::sum_series(h, std::numeric_limits<double>::epsilon(), m); return std::make_tuple(s, int(m)); }
//@ Continued fraction b0 + a1/(b1 + a2/(b2 + ...)) from its general terms (modified Lentz method) | C4 | value, terms used | a(n) = 1; b(n) = 2; b0 = 1; max_terms = 10000
std::tuple<double, int> boost_continued_fraction(Fn a, Fn b, double b0, unsigned max_terms) {
  struct G { typedef std::pair<double, double> result_type; const Fn& a; const Fn& b; double b0; int n; std::pair<double, double> operator()() { int k = n++; if (k == 0) return std::make_pair(0.0, b0); return std::make_pair(a(double(k)), b(double(k))); } }; G g{a, b, b0, 0}; std::uintmax_t m = max_terms; double r = boost::math::tools::continued_fraction_b(g, std::numeric_limits<double>::epsilon(), m); return std::make_tuple(r, int(m)); }
//@ Expansion of a number: continued fraction, Luroth or Engel | A6 | digits | x = 3.141592653589793; kind = simple continued fraction of simple continued fraction, centered continued fraction, Luroth expansion, Engel expansion
Vec boost_number_expansion(double x, int kind) { Vec r; namespace X = boost::math::tools;
  if (kind == 0) { X::simple_continued_fraction<double> c(x); for (auto d : c.partial_denominators()) r.push_back(double(d)); } else if (kind == 1) { X::centered_continued_fraction<double> c(x); for (auto d : c.partial_denominators()) r.push_back(double(d)); }
  else if (kind == 2) { X::luroth_expansion<double> c(x); for (auto d : c.digits()) r.push_back(double(d)); } else { X::engel_expansion<double> c(x); for (auto d : c.digits()) r.push_back(double(d)); } return r; }
//@ Prime numbers from a up to, but not including, b | C1 | primes | a = 0; b = 100
Vec boost_primes(unsigned a, unsigned b) { std::vector<std::uint64_t> p; boost::math::prime_range(std::uint64_t(a), std::uint64_t(b), p); return Vec(p.begin(), p.end()); }
//@ Condition number of the evaluation of f(x): relative change of the result per relative change of x | A3 | condition number | f(x) = tan(x); x = 1.57
double boost_condition_number(Fn f, double x) { return boost::math::tools::evaluation_condition_number(f, x); }
//@ Zeros of Bessel and Airy functions, from number first to number first + count - 1 | C10E | zeros | function = J of J, Y, Ai, Bi; order = 0; first = 1; count = 10
Vec boost_bessel_zeros(int function, double order, int first, unsigned count) { Vec r; if (function == 0) boost::math::cyl_bessel_j_zero(order, first, count, std::back_inserter(r)); else if (function == 1) boost::math::cyl_neumann_zero(order, first, count, std::back_inserter(r)); else if (function == 2) boost::math::airy_ai_zero<double>(first, count, std::back_inserter(r)); else boost::math::airy_bi_zero<double>(first, count, std::back_inserter(r)); return r; }
//@ Jacobi elliptic functions sn, cn and dn together | C13 | sn, cn, dn | k = 0.5; u = 1.2
std::tuple<double, double, double> boost_jacobi_elliptic(double k, double u) { double c, d; double s = boost::math::jacobi_elliptic(k, u, &c, &d); return std::make_tuple(s, c, d); }
//@ log(exp(x1) + exp(x2) + ...) without overflow | C4B | value | x = 1000, 1001, 999
double boost_logsumexp(Vec x) { return boost::math::logsumexp(x); }
template <unsigned p> Rows daub(int refine, unsigned n) { boost::math::daubechies_scaling<double, p> phi(refine); boost::math::daubechies_wavelet<double, p> psi(refine); Rows o; double a = std::min(phi.support().first, psi.support().first), b = std::max(phi.support().second, psi.support().second); for (unsigned i = 0; i <= n; ++i) { double x = a + (b - a)*i/n; Vec r{x, phi(x), psi(x)}; o.push_back(r); } return o; }
//@ Daubechies scaling function and wavelet: table and curve | J3 | curve[x, scaling function, wavelet] | vanishing_moments = 4 of 2, 3, 4, 5, 6, 8, 10; refinements = 7; curve_points = 200
Rows boost_daubechies(int vanishing_moments, int refinements, unsigned curve_points) { if (curve_points < 1) curve_points = 1; if (refinements < 1 || refinements > 12) throw std::domain_error("Use 1 to 12 refinements");
  switch (vanishing_moments) { case 0: return daub<2>(refinements, curve_points); case 1: return daub<3>(refinements, curve_points); case 2: return daub<4>(refinements, curve_points); case 3: return daub<5>(refinements, curve_points); case 4: return daub<6>(refinements, curve_points); case 5: return daub<8>(refinements, curve_points); default: return daub<10>(refinements, curve_points); } }
template <unsigned p> std::tuple<Vec, Vec, Rows> daubf(double w, unsigned n) { Vec a, b; for (double x : boost::math::filters::daubechies_scaling_filter<double, p>()) a.push_back(x); for (double x : boost::math::filters::daubechies_wavelet_filter<double, p>()) b.push_back(x);
  Rows o; for (unsigned i = 0; i <= n; ++i) { double x = w*i/n; Cx f = boost::math::fourier_transform_daubechies_scaling<double, p>(x), g = boost::math::fourier_transform_daubechies_wavelet<double, p>(x); Vec r{x, std::abs(f), std::abs(g), f.real(), f.imag(), g.real(), g.imag()}; o.push_back(r); } return std::make_tuple(a, b, o); }
//@ Daubechies filters and Fourier transforms of the scaling function and of the wavelet | J3 | scaling filter, wavelet filter, transform[omega, scaling modulus, wavelet modulus, scaling real, scaling imaginary, wavelet real, wavelet imaginary] | vanishing_moments = 4 of 2, 3, 4, 5, 6, 8, 10; omega_max = 20; curve_points = 200
std::tuple<Vec, Vec, Rows> boost_daubechies_filters(int vanishing_moments, double omega_max, unsigned curve_points) { if (curve_points < 1) curve_points = 1;
  switch (vanishing_moments) { case 0: return daubf<2>(omega_max, curve_points); case 1: return daubf<3>(omega_max, curve_points); case 2: return daubf<4>(omega_max, curve_points); case 3: return daubf<5>(omega_max, curve_points); case 4: return daubf<6>(omega_max, curve_points); case 5: return daubf<8>(omega_max, curve_points); default: return daubf<10>(omega_max, curve_points); } }
//@ Discrete Fourier transform of real or complex values, any length | J1A2 | transform[k, real, imaginary, amplitude, phase] | x = 1, 2, 3, 4, 3, 2, 1, 0; direction = forward of forward, inverse
Rows boost_fft(CVec x, int direction) { boost::math::tools::fft<Cx> p(x.size()); CVec v = x; if (direction == 0) p.transform(v); else p.inverse_transform(v); Rows o; for (std::size_t i = 0; i < v.size(); ++i) { Vec r{double(i), v[i].real(), v[i].imag(), std::abs(v[i]), std::atan2(v[i].imag(), v[i].real())}; o.push_back(r); } return o; }
//@ Norms of a vector | D1A3 | total variation, sup norm, L1 norm, L2 norm, nonzero values, Lp norm | v = 3, -4, 0, 12; p = 3
std::tuple<double, double, double, double, int, double> boost_norms(Vec v, unsigned p) { namespace X = boost::math::tools; return std::make_tuple(double(X::total_variation(v)), double(X::sup_norm(v)), double(X::l1_norm(v)), double(X::l2_norm(v)), int(X::l0_pseudo_norm(v)), double(X::lp_norm(v, p))); }
//@ Distances between two vectors | D1A3 | sup distance, L1 distance, L2 distance, different values, Lp distance | u = 1, 2, 3; v = 2, 0, 3; p = 3
std::tuple<double, double, double, int, double> boost_distances(Vec u, Vec v, unsigned p) { same(u, v); namespace X = boost::math::tools; return std::make_tuple(double(X::sup_distance(u, v)), double(X::l1_distance(u, v)), double(X::l2_distance(u, v)), int(X::hamming_distance(u, v)), double(X::lp_distance(u, v, p))); }
template <class H> H hyper_op(const H& a, const H& b, int op, int n) { switch (op) { case 0: return a + b; case 1: return a - b; case 2: return a*b; case 3: return a/b; case 4: return conj(a); case 5: return exp(a); case 6: return cos(a); case 7: return sin(a); case 8: return tan(a); case 9: return cosh(a); case 10: return sinh(a); case 11: return tanh(a); default: return pow(a, n); } }
//@ Quaternion arithmetic and functions | A4 | result, norm of the result | a = 1, 2, 3, 4; ?b = 0.5, -1, 0, 2; operation = a x b of a + b, a - b, a x b, a / b, conjugate of a, exp(a), cos(a), sin(a), tan(a), cosh(a), sinh(a), tanh(a), a^n; n = 2
//# Each quaternion has four components: real, i, j, k.
std::tuple<Vec, double> boost_quaternion(Vec a, Vec b, int operation, int n) { if (a.size() != 4) throw std::domain_error("A quaternion has four components"); if (b.empty()) b.resize(4); if (b.size() != 4) throw std::domain_error("A quaternion has four components"); typedef boost::math::quaternion<double> H; H x(a[0], a[1], a[2], a[3]), y(b[0], b[1], b[2], b[3]);
  H r = hyper_op(x, y, operation, n); Vec v{r.R_component_1(), r.R_component_2(), r.R_component_3(), r.R_component_4()}; return std::make_tuple(v, abs(r)); }
//@ Octonion arithmetic and functions | A4 | result, norm of the result | a = 1, 2, 3, 4, 5, 6, 7, 8; ?b = 1, 0, 0, 1, 0, 0, 0, 2; operation = a x b of a + b, a - b, a x b, a / b, conjugate of a, exp(a), cos(a), sin(a), tan(a), cosh(a), sinh(a), tanh(a), a^n; n = 2
std::tuple<Vec, double> boost_octonion(Vec a, Vec b, int operation, int n) { if (a.size() != 8) throw std::domain_error("An octonion has eight components"); if (b.empty()) b.resize(8); if (b.size() != 8) throw std::domain_error("An octonion has eight components"); typedef boost::math::octonion<double> H; H x(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]), y(b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]);
  H r = hyper_op(x, y, operation, n); Vec v{r.R_component_1(), r.R_component_2(), r.R_component_3(), r.R_component_4(), r.R_component_5(), r.R_component_6(), r.R_component_7(), r.R_component_8()}; return std::make_tuple(v, abs(r)); }
// ---------------------------------------------------------------- statistics
//@ Descriptive statistics of a sample | L1A1 | values, mean, median, mode, variance, sample variance, sample standard deviation, skewness, kurtosis, excess kurtosis, median absolute deviation, interquartile range, Gini coefficient, Hoyer sparsity | v = 2.1, 3.4, 1.9, 5.6, 4.4, 3.4, 2.8, 4.9
std::tuple<int, double, double, Vec, double, double, double, double, double, double, double, double, double, double> boost_statistics(Vec v) { namespace S = boost::math::statistics; if (v.size() < 2) throw std::domain_error("At least two values are needed"); Vec a = v, b = v, c = v, d = v, e = v; std::sort(e.begin(), e.end()); Vec m; S::mode(e.begin(), e.end(), std::back_inserter(m));
  std::sort(d.begin(), d.end()); double sv = S::sample_variance(v), g = d.front() >= 0 && d.back() > 0 ? S::gini_coefficient(d) : nan_; return std::make_tuple(int(v.size()), S::mean(v), S::median(a), m, S::variance(v), sv, std::sqrt(sv), S::skewness(v), S::kurtosis(v), S::excess_kurtosis(v), S::median_absolute_deviation(b), S::interquartile_range(c), g, S::hoyer_sparsity(v)); }
//@ Correlation, covariance and straight line fit of two samples | L1B | mean of x, mean of y, covariance, correlation coefficient, Chatterjee correlation, intercept, slope, R squared, fit[x, y, line] | x = 1, 2, 3, 4, 5, 6; y = 2.1, 3.9, 6.2, 7.8, 10.1, 12.2
std::tuple<double, double, double, double, double, double, double, double, Rows> boost_correlation(Vec x, Vec y) { same(x, y); namespace S = boost::math::statistics; auto m = S::means_and_covariance(x, y); auto l = S::simple_ordinary_least_squares_with_R_squared(x, y); std::vector<std::pair<double, double>> q; for (std::size_t i = 0; i < x.size(); ++i) q.push_back(std::make_pair(x[i], y[i])); std::sort(q.begin(), q.end()); Vec u, v; for (auto& p : q) { u.push_back(p.first); v.push_back(p.second); }
  Rows f; for (std::size_t i = 0; i < u.size(); ++i) { Vec r{u[i], v[i], std::get<0>(l) + std::get<1>(l)*u[i]}; f.push_back(r); } return std::make_tuple(double(std::get<0>(m)), double(std::get<1>(m)), double(std::get<2>(m)), double(S::correlation_coefficient(x, y)), double(S::chatterjee_correlation(u, v)), double(std::get<0>(l)), double(std::get<1>(l)), double(std::get<2>(l)), f); }
//@ Test of the mean of one sample or of two samples (t or z statistic) | L4A1 | statistic, p-value | x = 5.1, 4.9, 5.6, 5.8, 6.0, 5.4; ?y = 5.6, 6.1, 6.3, 5.9, 6.6, 6.2; assumed_mean = 5; test = two samples, t of one sample, t; two samples, t; paired samples, t; one sample, z; two samples, z
//# Tests with one sample use x and the assumed mean; the others use x and y. The p-value is two-sided.
std::tuple<double, double> boost_mean_test(Vec x, Vec y, double assumed_mean, int test) { namespace S = boost::math::statistics; std::pair<double, double> r; if (x.size() < 2 || ((test == 1 || test == 2 || test == 4) && y.size() < 2)) throw std::domain_error("Each sample needs at least two values");
  switch (test) { case 0: r = S::one_sample_t_test(x, assumed_mean); break; case 1: r = S::two_sample_t_test(x, y); break; case 2: same(x, y); r = S::paired_samples_t_test(x, y); break; case 3: r = S::one_sample_z_test(x, assumed_mean); break; default: r = S::two_sample_z_test(x, y); } return std::make_tuple(r.first, r.second); }
//@ Tests of a sequence: independence, randomness and normality | L4A1 | Ljung-Box statistic, Ljung-Box p-value, runs statistic, runs p-value, Anderson-Darling normality statistic | v = 0.4, -0.3, 1.2, -0.8, 0.1, 0.9, -1.4, 0.6, -0.2, 0.3, -0.7, 1.1; lags = -1
//# lags = -1 selects the usual number of lags. The Anderson-Darling statistic uses the mean and the variance of the sample.
std::tuple<double, double, double, double, double> boost_sequence_tests(Vec v, int lags) { namespace S = boost::math::statistics; if (v.size() < 4) throw std::domain_error("At least four values are needed"); auto l = S::ljung_box(v, std::int64_t(lags)); auto r = S::runs_above_and_below_median(v); Vec s = v; std::sort(s.begin(), s.end()); double m = S::mean(v), d = std::sqrt(S::sample_variance(v)); return std::make_tuple(double(l.first), double(l.second), double(r.first), double(r.second), double(S::anderson_darling_normality_statistic(s, m, d))); }
//@ Signal to noise ratio of a noisy signal | L10A1 | oracle SNR (dB), mean-invariant oracle SNR (dB), M2M4 estimate (dB) | signal = 1, -1, 1, -1, 1, 1, -1, -1; noisy = 1.1, -0.9, 0.95, -1.2, 1.05, 0.8, -1.1, -0.85
//# The first two need the signal without noise; the last estimate uses only the noisy signal.
std::tuple<double, double, double> boost_signal_to_noise(Vec signal, Vec noisy) { same(signal, noisy); namespace S = boost::math::statistics; return std::make_tuple(double(S::oracle_snr_db(signal, noisy)), double(S::mean_invariant_oracle_snr_db(signal, noisy)), double(S::m2m4_snr_estimator_db(noisy))); }
//@ Confidence limits of a probability of success (binomial, negative binomial or geometric trials) | L4A1 | lower limit, upper limit | trials = 50; successes = 12; confidence = 0.95; model = binomial, exact (Clopper-Pearson) of binomial, exact (Clopper-Pearson); binomial, Jeffreys prior; negative binomial; geometric
std::tuple<double, double> boost_probability_limits(double trials, double successes, double confidence, int model) { double a = (1 - confidence)/2; if (!(a > 0 && a < 0.5)) throw std::domain_error("The confidence must be between 0 and 1"); typedef boost::math::binomial_distribution<> B; typedef boost::math::negative_binomial_distribution<> N; typedef boost::math::geometric_distribution<> G; double l, u;
  if (model == 0) { l = B::find_lower_bound_on_p(trials, successes, a); u = B::find_upper_bound_on_p(trials, successes, a); } else if (model == 1) { l = B::find_lower_bound_on_p(trials, successes, a, B::jeffreys_prior_interval); u = B::find_upper_bound_on_p(trials, successes, a, B::jeffreys_prior_interval); }
  else if (model == 2) { l = N::find_lower_bound_on_p(trials, successes, a); u = N::find_upper_bound_on_p(trials, successes, a); } else { l = G::find_lower_bound_on_p(trials, a); u = G::find_upper_bound_on_p(trials, a); } return std::make_tuple(l, u); }
//@ Sample size: observations needed to detect a difference of means or of variances, and number of trials | L7 | sample size | problem = difference in means of difference in means, difference in variances, minimum trials, maximum trials; difference = 0.3; deviation = 0.13; alpha = 0.025; beta = 0.025; events = 5; probability = 0.1
//# Means: difference from the mean and standard deviation. Variances: difference of the variance and nominal variance in deviation. Trials: events observed with the given probability and risk alpha.
double boost_sample_size(int problem, double difference, double deviation, double alpha, double beta, double events, double probability) {
  if (problem == 0) return std::ceil(boost::math::students_t_distribution<>::find_degrees_of_freedom(difference, alpha, beta, deviation)) + 1; if (problem == 1) return std::ceil(boost::math::chi_squared_distribution<>::find_degrees_of_freedom(difference, alpha, beta, deviation)) + 1;
  if (problem == 2) return std::ceil(boost::math::binomial_distribution<>::find_minimum_number_of_trials(events, probability, alpha)); return std::floor(boost::math::binomial_distribution<>::find_maximum_number_of_trials(events, probability, alpha)); }
//@ Location or scale of a distribution that gives a chosen probability below z | L5A2 | result | distribution = normal of normal, logistic, Laplace, Cauchy; find = location of location, scale; z = 2.9; probability = 0.95; other = 0.1
//# When the location is wanted, other is the scale; when the scale is wanted, other is the location.
double boost_find_parameter(int distribution, int find, double z, double probability, double other) { using namespace boost::math;
  switch (distribution*2 + find) { case 0: return find_location<normal>(z, probability, other); case 1: return find_scale<normal>(z, probability, other); case 2: return find_location<logistic>(z, probability, other); case 3: return find_scale<logistic>(z, probability, other); case 4: return find_location<laplace>(z, probability, other); case 5: return find_scale<laplace>(z, probability, other); case 6: return find_location<cauchy>(z, probability, other); default: return find_scale<cauchy>(z, probability, other); } }
//@ Hyperexponential distribution with any number of phases | L5A1 | density, cumulative, upper tail, mean, variance | probabilities = 0.2, 0.3, 0.5; rates = 0.5, 1, 2; x = 1.2
std::tuple<double, double, double, double, double> boost_hyperexponential(Vec probabilities, Vec rates, double x) { same(probabilities, rates); boost::math::hyperexponential_distribution<> d(probabilities, rates); return std::make_tuple(pdf(d, x), cdf(d, x), cdf(complement(d, x)), mean(d), variance(d)); }
}
