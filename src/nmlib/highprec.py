"""Special functions beyond 16 digits.

Many approximations of the libraries stop at the digits that their authors needed for binary64 or for the machines of
their time.  In the formats with more digits the functions of this table are evaluated again with mpmath, which has no
fixed limit, and the new value replaces the old one only when both agree in the digits that the translated routine gives.
Part of Numerical_Methods_Library.  MIT License."""
_table = {}
def _(names, f):
    for n in names.split(): _table[n] = f
def _fill():
    half = lambda m: m.mpf(1)/2
    # gamma and related functions
    _('gsl_sf_gamma boost_tgamma dgamma gamma cgamma', lambda m, x: m.gamma(x)); _('gsl_sf_lngamma boost_lgamma dlngam alngam', lambda m, x: m.log(abs(m.gamma(x))) if x < 0 else m.loggamma(x)); _('clngam', lambda m, z: m.loggamma(z))
    _('gsl_sf_gammainv dgamr gamr cgamr', lambda m, x: m.rgamma(x)); _('gsl_sf_gammastar', lambda m, x: m.exp(m.loggamma(x) - (x - half(m))*m.log(x) + x)/m.sqrt(2*m.pi)); _('boost_tgamma1pm1', lambda m, x: m.gamma(1 + x) - 1); _('gsl_sf_lngamma1p', lambda m, x: m.loggamma(1 + x))
    _('gsl_sf_psi boost_digamma dpsi psi cpsi gsl_sf_psi_int', lambda m, x: m.digamma(x)); _('gsl_sf_psi_1 gsl_sf_psi_1_int boost_trigamma', lambda m, x: m.psi(1, x)); _('gsl_sf_psi_n boost_polygamma', lambda m, n, x: m.psi(n, x)); _('gsl_sf_psi_1piy', lambda m, y: m.re(m.digamma(m.mpc(1, y))))
    _('gsl_sf_fact boost_factorial dfac fac', lambda m, n: m.factorial(n)); _('gsl_sf_doublefact boost_double_factorial', lambda m, n: m.fac2(n)); _('gsl_sf_lnfact', lambda m, n: m.loggamma(n + 1)); _('gsl_sf_lndoublefact', lambda m, n: m.log(m.fac2(n)))
    _('gsl_sf_choose boost_binomial_coefficient dbinom binom', lambda m, n, k: m.binomial(n, k)); _('gsl_sf_lnchoose', lambda m, n, k: m.log(m.binomial(n, k))); _('gsl_sf_taylorcoeff', lambda m, n, x: x**n/m.factorial(n))
    _('gsl_sf_beta boost_beta dbeta beta cbeta', lambda m, a, b: m.beta(a, b)); _('gsl_sf_lnbeta dlbeta albeta', lambda m, a, b: m.log(m.beta(a, b))); _('gsl_sf_poch boost_rising_factorial dpoch poch', lambda m, a, x: m.rf(a, x)); _('gsl_sf_lnpoch', lambda m, a, x: m.log(m.rf(a, x))); _('gsl_sf_pochrel dpoch1 poch1', lambda m, a, x: (m.rf(a, x) - 1)/x if x else m.digamma(a)); _('boost_falling_factorial', lambda m, x, n: m.ff(x, n))
    _('boost_tgamma_ratio', lambda m, a, b: m.gammaprod([a], [b])); _('boost_tgamma_delta_ratio', lambda m, a, d: m.gammaprod([a], [a + d]))
    P = lambda m, a, x: m.gammainc(a, 0, x, regularized=True); Q = lambda m, a, x: m.gammainc(a, x, regularized=True)
    _('gsl_sf_gamma_inc_P boost_gamma_p', P); _('gsl_sf_gamma_inc_Q boost_gamma_q', Q); _('gsl_sf_gamma_inc boost_tgamma_upper dgamic gamic', lambda m, a, x: m.gammainc(a, x)); _('boost_tgamma_lower dgami gami', lambda m, a, x: m.gammainc(a, 0, x)); _('dgamit gamit', lambda m, a, x: x**-a*P(m, a, x))
    _('boost_lgamma_p', lambda m, a, x: m.log(P(m, a, x))); _('boost_lgamma_q', lambda m, a, x: m.log(Q(m, a, x))); _('boost_gamma_p_derivative', lambda m, a, x: m.exp(-x)*x**(a - 1)*m.rgamma(a))
    I = lambda m, a, b, x: m.betainc(a, b, 0, x, regularized=True)
    _('gsl_sf_beta_inc boost_ibeta', I); _('gsl_sf_beta_inc_Q boost_ibetac', lambda m, a, b, x: I(m, b, a, 1 - x)); _('dbetai betai', lambda m, x, p, q: I(m, p, q, x)); _('boost_beta_lower', lambda m, a, b, x: m.betainc(a, b, 0, x)); _('boost_betac', lambda m, a, b, x: m.betainc(b, a, 0, 1 - x)); _('boost_ibeta_derivative', lambda m, a, b, x: x**(a - 1)*(1 - x)**(b - 1)/m.beta(a, b))
    # error function and its relatives
    _('gsl_sf_erf boost_erf derf erf', lambda m, x: m.erf(x)); _('gsl_sf_erfc boost_erfc derfc erfc', lambda m, x: m.erfc(x)); _('gsl_sf_log_erfc', lambda m, x: m.log(m.erfc(x))); _('gsl_sf_erfcx', lambda m, x: m.exp(x*x)*m.erfc(x)); _('gsl_sf_erf_Z', lambda m, x: m.npdf(x)); _('gsl_sf_erf_Q', lambda m, x: m.erfc(x/m.sqrt(2))/2)
    _('gsl_sf_hazard', lambda m, x: m.npdf(x)/(m.erfc(x/m.sqrt(2))/2)); _('gsl_sf_dawson ddaws daws', lambda m, x: m.exp(-x*x)*m.erfi(x)*m.sqrt(m.pi)/2); _('boost_erf_inv', lambda m, p: m.erfinv(p)); _('boost_erfc_inv', lambda m, q: m.erfinv(1 - q))
    # exponential, sine and cosine integrals
    _('gsl_sf_expint_E1 de1 e1', lambda m, x: m.e1(x) if x > 0 else -m.ei(-x)); _('gsl_sf_expint_E2', lambda m, x: m.expint(2, x)); _('gsl_sf_expint_En boost_expint_n', lambda m, n, x: m.expint(n, x)); _('gsl_sf_expint_Ei boost_expint dei ei', lambda m, x: m.ei(x)); _('dli ali', lambda m, x: m.li(x))
    _('gsl_sf_Si', lambda m, x: m.si(x)); _('gsl_sf_Ci', lambda m, x: m.ci(x)); _('gsl_sf_Shi', lambda m, x: m.shi(x)); _('gsl_sf_Chi', lambda m, x: m.chi(x)); _('gsl_sf_atanint', lambda m, x: m.im(m.polylog(2, m.mpc(0, x)))); _('gsl_sf_expint_3', lambda m, x: m.gammainc(m.mpf(1)/3, 0, x**3)/3)
    _('gsl_sf_dilog', lambda m, x: m.re(m.polylog(2, x))); _('dspenc spenc', lambda m, x: m.re(m.polylog(2, x))); _('gsl_sf_clausen', lambda m, x: m.clsin(2, x)); _('gsl_sf_lambert_W0 boost_lambert_w0', lambda m, x: m.lambertw(x)); _('gsl_sf_lambert_Wm1 boost_lambert_wm1', lambda m, x: m.re(m.lambertw(x, -1)))
    _('boost_lambert_w0_prime', lambda m, x: (lambda w: w/(x*(1 + w)) if x else m.mpf(1))(m.lambertw(x))); _('boost_lambert_wm1_prime', lambda m, x: (lambda w: w/(x*(1 + w)))(m.re(m.lambertw(x, -1))))
    # zeta function
    _('gsl_sf_zeta gsl_sf_zeta_int boost_zeta', lambda m, s: m.zeta(s)); _('gsl_sf_zetam1 gsl_sf_zetam1_int', lambda m, s: m.zeta(s) - 1); _('gsl_sf_hzeta', lambda m, s, a: m.zeta(s, a)); _('gsl_sf_eta gsl_sf_eta_int', lambda m, s: m.altzeta(s))
    F = lambda m, j, x: -m.re(m.polylog(j + 1, -m.exp(x)))
    _('gsl_sf_fermi_dirac_int', F)
    for n, a, b in (('m1', -1, 1), ('0', 0, 1), ('1', 1, 1), ('2', 2, 1), ('mhalf', -1, 2), ('half', 1, 2), ('3half', 3, 2)): _('gsl_sf_fermi_dirac_' + n, lambda m, x, a=a, b=b: F(m, m.mpf(a)/b, x))
    for n in range(1, 7): _('gsl_sf_debye_%d' % n, lambda m, x, n=n: n/x**n*m.quad(lambda t: t**n/m.expm1(t) if t else m.mpf(n == 1), m.linspace(0, x, max(2, int(x/8) + 2))))
    for n in range(2, 6): _('gsl_sf_transport_%d' % n, lambda m, x, n=n: m.quad(lambda t: t**n*m.exp(t)/m.expm1(t)**2 if t else m.mpf(n == 2), m.linspace(0, x, max(2, int(x/8) + 2))))
    # Bessel functions
    R = lambda f: lambda m, x: f(m, x)
    for n in (0, 1):
        _('gsl_sf_bessel_J%d dbesj%d besj%d' % (n, n, n), lambda m, x, n=n: m.besselj(n, x)); _('gsl_sf_bessel_Y%d dbesy%d besy%d' % (n, n, n), lambda m, x, n=n: m.bessely(n, x)); _('gsl_sf_bessel_I%d dbesi%d besi%d' % (n, n, n), lambda m, x, n=n: m.besseli(n, x)); _('gsl_sf_bessel_K%d dbesk%d besk%d' % (n, n, n), lambda m, x, n=n: m.besselk(n, x))
        _('gsl_sf_bessel_I%d_scaled dbsi%de besi%de' % (n, n, n), lambda m, x, n=n: m.exp(-abs(x))*m.besseli(n, x)); _('gsl_sf_bessel_K%d_scaled dbsk%de besk%de' % (n, n, n), lambda m, x, n=n: m.exp(x)*m.besselk(n, x))
    _('gsl_sf_bessel_Jn gsl_sf_bessel_Jnu boost_cyl_bessel_j', lambda m, v, x: m.besselj(v, x)); _('gsl_sf_bessel_Yn gsl_sf_bessel_Ynu boost_cyl_neumann', lambda m, v, x: m.bessely(v, x)); _('gsl_sf_bessel_In gsl_sf_bessel_Inu boost_cyl_bessel_i', lambda m, v, x: m.besseli(v, x)); _('gsl_sf_bessel_Kn gsl_sf_bessel_Knu boost_cyl_bessel_k', lambda m, v, x: m.besselk(v, x))
    _('gsl_sf_bessel_In_scaled gsl_sf_bessel_Inu_scaled', lambda m, v, x: m.exp(-abs(x))*m.besseli(v, x)); _('gsl_sf_bessel_Kn_scaled gsl_sf_bessel_Knu_scaled', lambda m, v, x: m.exp(x)*m.besselk(v, x)); _('gsl_sf_bessel_lnKnu', lambda m, v, x: m.log(m.besselk(v, x)))
    _('boost_cyl_bessel_j_prime', lambda m, v, x: m.besselj(v, x, 1)); _('boost_cyl_neumann_prime', lambda m, v, x: (m.bessely(v - 1, x) - m.bessely(v + 1, x))/2); _('boost_cyl_bessel_i_prime', lambda m, v, x: (m.besseli(v - 1, x) + m.besseli(v + 1, x))/2); _('boost_cyl_bessel_k_prime', lambda m, v, x: -(m.besselk(v - 1, x) + m.besselk(v + 1, x))/2)
    j = lambda m, n, x: m.sqrt(m.pi/(2*x))*m.besselj(n + half(m), x); y = lambda m, n, x: m.sqrt(m.pi/(2*x))*m.bessely(n + half(m), x); i = lambda m, n, x: m.exp(-abs(x))*m.sqrt(m.pi/(2*x))*m.besseli(n + half(m), x); k = lambda m, n, x: m.exp(x)*m.sqrt(m.pi/(2*x))*m.besselk(n + half(m), x)
    for c, f, s in (('j', j, ''), ('y', y, ''), ('i', i, '_scaled'), ('k', k, '_scaled')):
        for n in (0, 1, 2): _('gsl_sf_bessel_%s%d%s' % (c, n, s), lambda m, x, n=n, f=f: f(m, n, x))
        _('gsl_sf_bessel_%sl%s' % (c, s), f)
    _('boost_sph_bessel', j); _('boost_sph_neumann', y); _('boost_sph_bessel_prime', lambda m, n, x: n/x*j(m, n, x) - j(m, n + 1, x)); _('boost_sph_neumann_prime', lambda m, n, x: n/x*y(m, n, x) - y(m, n + 1, x))
    _('boost_cyl_hankel_1', lambda m, v, x: m.hankel1(v, x)); _('boost_cyl_hankel_2', lambda m, v, x: m.hankel2(v, x)); _('boost_sph_hankel_1', lambda m, v, x: m.sqrt(m.pi/(2*x))*m.hankel1(v + half(m), x)); _('boost_sph_hankel_2', lambda m, v, x: m.sqrt(m.pi/(2*x))*m.hankel2(v + half(m), x))
    _('gsl_sf_bessel_zero_J0', lambda m, s: m.besseljzero(0, s)); _('gsl_sf_bessel_zero_J1', lambda m, s: m.besseljzero(1, s)); _('gsl_sf_bessel_zero_Jnu boost_cyl_bessel_j_zero', lambda m, v, s: m.besseljzero(v, s)); _('boost_cyl_neumann_zero', lambda m, v, s: m.besselyzero(v, s))
    # Airy functions
    z = lambda m, x: 2*x*m.sqrt(x)/3 if x > 0 else m.mpf(0)
    _('gsl_sf_airy_Ai boost_airy_ai dai ai', lambda m, x: m.airyai(x)); _('gsl_sf_airy_Bi boost_airy_bi dbi bi', lambda m, x: m.airybi(x)); _('gsl_sf_airy_Ai_deriv boost_airy_ai_prime', lambda m, x: m.airyai(x, derivative=1)); _('gsl_sf_airy_Bi_deriv boost_airy_bi_prime', lambda m, x: m.airybi(x, derivative=1))
    _('gsl_sf_airy_Ai_scaled daie aie', lambda m, x: m.exp(z(m, x))*m.airyai(x)); _('gsl_sf_airy_Bi_scaled dbie bie', lambda m, x: m.exp(-z(m, x))*m.airybi(x)); _('gsl_sf_airy_Ai_deriv_scaled', lambda m, x: m.exp(z(m, x))*m.airyai(x, derivative=1)); _('gsl_sf_airy_Bi_deriv_scaled', lambda m, x: m.exp(-z(m, x))*m.airybi(x, derivative=1))
    _('gsl_sf_airy_zero_Ai boost_airy_ai_zero', lambda m, s: m.airyaizero(s)); _('gsl_sf_airy_zero_Bi boost_airy_bi_zero', lambda m, s: m.airybizero(s)); _('gsl_sf_airy_zero_Ai_deriv', lambda m, s: m.airyaizero(s, derivative=1)); _('gsl_sf_airy_zero_Bi_deriv', lambda m, s: m.airybizero(s, derivative=1))
    # elliptic integrals and functions (the libraries use the modulus k, mpmath the parameter k^2)
    _('gsl_sf_ellint_Kcomp boost_comp_ellint_1', lambda m, k: m.ellipk(k*k)); _('gsl_sf_ellint_Ecomp boost_comp_ellint_2', lambda m, k: m.ellipe(k*k)); _('gsl_sf_ellint_F', lambda m, p, k: m.ellipf(p, k*k)); _('gsl_sf_ellint_E', lambda m, p, k: m.ellipe(p, k*k)); _('boost_ellint_1', lambda m, k, p: m.ellipf(p, k*k)); _('boost_ellint_2', lambda m, k, p: m.ellipe(p, k*k))
    _('gsl_sf_ellint_Pcomp', lambda m, k, n: m.ellippi(-n, k*k)); _('gsl_sf_ellint_P', lambda m, p, k, n: m.ellippi(-n, p, k*k)); _('boost_comp_ellint_3', lambda m, k, n: m.ellippi(n, k*k)); _('boost_ellint_3', lambda m, k, n, p: m.ellippi(n, p, k*k)); _('boost_comp_ellint_d', lambda m, k: (m.ellipk(k*k) - m.ellipe(k*k))/(k*k)); _('boost_ellint_d', lambda m, k, p: (m.ellipf(p, k*k) - m.ellipe(p, k*k))/(k*k)); _('gsl_sf_ellint_D', lambda m, p, k: (m.ellipf(p, k*k) - m.ellipe(p, k*k))/(k*k))
    _('gsl_sf_ellint_RF boost_ellint_rf', lambda m, x, y, z: m.elliprf(x, y, z)); _('drf rf', lambda m, x, y, z, e: m.elliprf(x, y, z)); _('gsl_sf_ellint_RD boost_ellint_rd', lambda m, x, y, z: m.elliprd(x, y, z)); _('drd rd', lambda m, x, y, z, e: m.elliprd(x, y, z)); _('gsl_sf_ellint_RC boost_ellint_rc', lambda m, x, y: m.elliprc(x, y)); _('drc rc', lambda m, x, y, e: m.elliprc(x, y)); _('gsl_sf_ellint_RJ boost_ellint_rj', lambda m, x, y, z, p: m.elliprj(x, y, z, p)); _('drj rj', lambda m, x, y, z, p, e: m.elliprj(x, y, z, p)); _('boost_ellint_rg', lambda m, x, y, z: m.elliprg(x, y, z))
    for f in 'sn cn dn cd cs dc ds nc nd ns sc sd'.split(): _('boost_jacobi_' + f, lambda m, k, u, f=f: m.ellipfun(f, u, k=k))
    for n in range(1, 5): _('boost_jacobi_theta%d' % n, lambda m, x, q, n=n: m.jtheta(n, x, q)); _('boost_jacobi_theta%dtau' % n, lambda m, x, t, n=n: m.jtheta(n, x, m.exp(-m.pi*t)))
    # hypergeometric functions
    _('gsl_sf_hyperg_0F1 boost_hypergeometric_0f1', lambda m, b, z: m.hyp0f1(b, z)); _('gsl_sf_hyperg_1F1 gsl_sf_hyperg_1F1_int boost_hypergeometric_1f1', lambda m, a, b, z: m.hyp1f1(a, b, z)); _('boost_hypergeometric_1f1_regularized gsl_sf_hyperg_1F1_renorm', lambda m, a, b, z: m.hyp1f1(a, b, z)*m.rgamma(b)); _('boost_log_hypergeometric_1f1', lambda m, a, b, z: m.log(abs(m.hyp1f1(a, b, z))))
    _('gsl_sf_hyperg_2F1', lambda m, a, b, c, x: m.hyp2f1(a, b, c, x)); _('gsl_sf_hyperg_2F1_renorm', lambda m, a, b, c, x: m.hyp2f1(a, b, c, x)*m.rgamma(c)); _('gsl_sf_hyperg_2F1_conj', lambda m, r, i, c, x: m.re(m.hyp2f1(m.mpc(r, i), m.mpc(r, -i), c, x))); _('gsl_sf_hyperg_2F1_conj_renorm', lambda m, r, i, c, x: m.re(m.hyp2f1(m.mpc(r, i), m.mpc(r, -i), c, x))*m.rgamma(c)); _('gsl_sf_hyperg_U gsl_sf_hyperg_U_int dchu chu', lambda m, a, b, x: m.hyperu(a, b, x)); _('boost_hypergeometric_1f0', lambda m, a, z: (1 - z)**-a); _('gsl_sf_hyperg_2F0', lambda m, a, b, x: m.hyp2f0(a, b, x))
    # orthogonal polynomials and Legendre functions
    _('gsl_sf_legendre_Pl boost_legendre_p', lambda m, n, x: m.legendre(n, x)); _('gsl_sf_legendre_Q0', lambda m, x: m.log(abs((1 + x)/(1 - x)))/2); _('gsl_sf_legendre_Q1', lambda m, x: x*m.log(abs((1 + x)/(1 - x)))/2 - 1); _('gsl_sf_laguerre_n', lambda m, n, a, x: m.laguerre(n, a, x)); _('gsl_sf_gegenpoly_n', lambda m, n, a, x: m.gegenbauer(n, a, x))
    A = lambda m, l, k, x: m.re(m.legenp(l, k, x, type=2 if abs(x) <= 1 else 3)); _('gsl_sf_legendre_Plm boost_assoc_legendre_p', A); _('gsl_sf_legendre_sphPlm', lambda m, l, k, x: m.sqrt((2*l + 1)/(4*m.pi)*m.factorial(l - k)/m.factorial(l + k))*A(m, l, k, x)); _('gsl_sf_conicalP_0', lambda m, t, x: A(m, m.mpc(-half(m), t), 0, x)); _('gsl_sf_conicalP_1', lambda m, t, x: A(m, m.mpc(-half(m), t), 1, x)); _('gsl_sf_legendre_Ql', lambda m, l, x: m.re(m.legenq(l, 0, x, type=2 if abs(x) < 1 else 3)))
    _('gsl_sf_exprel_n', lambda m, n, x: m.hyp1f1(1, n + 1, x)); _('gsl_sf_exp2', lambda m, x: m.mpf(2)**x); _('gsl_sf_multiply', lambda m, x, y: x*y); _('gsl_sf_hydrogenicR', lambda m, n, l, Z, r: (lambda q: 2*Z*m.sqrt(Z)/n**2*m.sqrt(m.factorial(n - l - 1)/m.factorial(n + l))*m.exp(-q/2)*q**l*m.laguerre(n - l - 1, 2*l + 1, q))(2*Z*r/n)); _('gsl_sf_hydrogenicR_1', lambda m, Z, r: 2*Z*m.sqrt(Z)*m.exp(-Z*r))
    _('gsl_sf_synchrotron_2', lambda m, x: x*m.besselk(m.mpf(2)/3, x)); _('boost_owens_t', lambda m, h, a: m.quad(lambda t: m.exp(-h*h*(1 + t*t)/2)/(1 + t*t), m.linspace(0, a, 3))/(2*m.pi)); _('boost_bernoulli_b2n', lambda m, n: m.bernoulli(2*n))
    # elementary functions near points where digits are lost
    _('gsl_sf_log1p gsl_log1p boost_log1p dlnrel alnrel', lambda m, x: m.log1p(x)); _('gsl_sf_log1pmx boost_log1pmx', lambda m, x: m.log1p(x) - x); _('gsl_sf_expm1 gsl_expm1 boost_expm1', lambda m, x: m.expm1(x)); _('gsl_sf_exprel dexprl exprel', lambda m, x: m.expm1(x)/x if x else m.mpf(1)); _('gsl_sf_exprel_2', lambda m, x: 2*(m.expm1(x) - x)/(x*x) if x else m.mpf(1)); _('boost_sqrt1pm1', lambda m, x: m.sqrt(1 + x) - 1); _('boost_powm1', lambda m, x, y: x**y - 1); _('boost_cbrt dcbrt cbrt', lambda m, x: m.sign(x)*m.cbrt(abs(x)))
    _('gsl_sf_log', lambda m, x: m.log(x)); _('gsl_sf_log_abs', lambda m, x: m.log(abs(x))); _('gsl_sf_sin', lambda m, x: m.sin(x)); _('gsl_sf_cos', lambda m, x: m.cos(x)); _('gsl_sf_exp', lambda m, x: m.exp(x)); _('gsl_sf_exp_mult', lambda m, x, y: y*m.exp(x)); _('gsl_sf_lnsinh', lambda m, x: m.log(m.sinh(x))); _('gsl_sf_lncosh', lambda m, x: m.log(m.cosh(x))); _('gsl_sf_hypot', lambda m, x, y: m.hypot(x, y)); _('gsl_sf_sinc', lambda m, x: m.sincpi(x)); _('boost_sin_pi', lambda m, x: m.sinpi(x)); _('boost_cos_pi', lambda m, x: m.cospi(x)); _('boost_sinc_pi', lambda m, x: m.sinc(x)); _('boost_sinhc_pi', lambda m, x: m.sinh(x)/x if x else m.mpf(1))
    _('gsl_acosh boost_acosh dacosh acosh', lambda m, x: m.acosh(x)); _('gsl_asinh boost_asinh dasinh asinh', lambda m, x: m.asinh(x)); _('gsl_atanh boost_atanh datanh atanh', lambda m, x: m.atanh(x)); _('dcot cot', lambda m, x: m.cot(x)); _('dcosdg cosdg', lambda m, x: m.cos(m.radians(x))); _('dsindg sindg', lambda m, x: m.sin(m.radians(x)))
    # normal, chi-square, gamma, beta, t and F distributions
    N = lambda m, x: m.erfc(-x/m.sqrt(2))/2
    def pair(n, f): _(n + 'P', f); _(n + 'Q', lambda m, *a: 1 - f(m, *a))
    _('gsl_cdf_ugaussian_P', N); _('gsl_cdf_ugaussian_Q', lambda m, x: N(m, -x)); _('gsl_cdf_gaussian_P', lambda m, x, s: N(m, x/s)); _('gsl_cdf_gaussian_Q', lambda m, x, s: N(m, -x/s)); _('gsl_cdf_lognormal_P', lambda m, x, z, s: N(m, (m.log(x) - z)/s)); _('gsl_cdf_lognormal_Q', lambda m, x, z, s: N(m, (z - m.log(x))/s)); _('boost_normal_cdf', lambda m, x, u, s: N(m, (x - u)/s)); _('boost_normal_sf', lambda m, x, u, s: N(m, (u - x)/s)); _('boost_lognormal_cdf', lambda m, x, z, s: N(m, (m.log(x) - z)/s)); _('boost_lognormal_sf', lambda m, x, z, s: N(m, (z - m.log(x))/s))
    E = lambda m, p: -m.sqrt(2)*m.erfinv(1 - 2*p)
    _('gsl_cdf_ugaussian_Pinv', E); _('gsl_cdf_ugaussian_Qinv', lambda m, p: -E(m, p)); _('gsl_cdf_gaussian_Pinv', lambda m, p, s: s*E(m, p)); _('gsl_cdf_gaussian_Qinv', lambda m, p, s: -s*E(m, p)); _('boost_normal_quantile', lambda m, p, u, s: u + s*E(m, p)); _('boost_normal_isf', lambda m, p, u, s: u - s*E(m, p))
    _('gsl_cdf_chisq_P boost_chi_squared_cdf', lambda m, x, n: P(m, m.mpf(n)/2, x/2)); _('gsl_cdf_chisq_Q boost_chi_squared_sf', lambda m, x, n: Q(m, m.mpf(n)/2, x/2)); _('gsl_cdf_gamma_P boost_gamma_cdf', lambda m, x, a, b: P(m, a, x/b)); _('gsl_cdf_gamma_Q boost_gamma_sf', lambda m, x, a, b: Q(m, a, x/b)); _('gsl_cdf_poisson_P boost_poisson_cdf', lambda m, k, u: Q(m, m.floor(k) + 1, u)); _('gsl_cdf_poisson_Q boost_poisson_sf', lambda m, k, u: P(m, m.floor(k) + 1, u))
    _('gsl_cdf_beta_P boost_beta_cdf', lambda m, x, a, b: I(m, a, b, x)); _('gsl_cdf_beta_Q boost_beta_sf', lambda m, x, a, b: I(m, b, a, 1 - x)); _('gsl_cdf_fdist_P boost_fisher_f_cdf', lambda m, x, a, b: I(m, a/m.mpf(2), b/m.mpf(2), a*x/(a*x + b))); _('gsl_cdf_fdist_Q boost_fisher_f_sf', lambda m, x, a, b: I(m, b/m.mpf(2), a/m.mpf(2), b/(a*x + b)))
    t = lambda m, x, n: I(m, n/m.mpf(2), half(m), n/(n + x*x))/2
    _('gsl_cdf_tdist_P boost_students_t_cdf', lambda m, x, n: 1 - t(m, x, n) if x > 0 else t(m, x, n)); _('gsl_cdf_tdist_Q boost_students_t_sf', lambda m, x, n: t(m, x, n) if x > 0 else 1 - t(m, x, n)); _('gsl_ran_tdist_pdf boost_students_t_pdf', lambda m, x, n: m.gammaprod([(n + 1)/m.mpf(2)], [n/m.mpf(2)])/m.sqrt(n*m.pi)*(1 + x*x/n)**(-(n + 1)/m.mpf(2)))
    _('gsl_cdf_binomial_P', lambda m, k, p, n: I(m, n - k, k + 1, 1 - p)); _('boost_binomial_cdf', lambda m, k, n, p: I(m, n - k, k + 1, 1 - p)); _('gsl_ran_ugaussian_pdf', lambda m, x: m.npdf(x)); _('gsl_ran_gaussian_pdf', lambda m, x, s: m.npdf(x, 0, s)); _('boost_normal_pdf', lambda m, x, u, s: m.npdf(x, u, s)); _('gsl_ran_gamma_pdf boost_gamma_pdf', lambda m, x, a, b: x**(a - 1)*m.exp(-x/b)*m.rgamma(a)/b**a); _('gsl_ran_chisq_pdf boost_chi_squared_pdf', lambda m, x, n: (x/2)**(n/m.mpf(2) - 1)*m.exp(-x/2)*m.rgamma(n/m.mpf(2))/2); _('gsl_ran_beta_pdf boost_beta_pdf', lambda m, x, a, b: x**(a - 1)*(1 - x)**(b - 1)/m.beta(a, b)); _('gsl_ran_poisson_pdf boost_poisson_pdf', lambda m, k, u: m.exp(-u)*u**k/m.factorial(k))
    def H(m, x, r, n, t): return m.binomial(r, x)*m.binomial(t - r, n - x)/m.binomial(t, n)                  # hypergeometric distribution of Boost
    def S(m, a, b, r, n, t):
        if b - a > 3000: raise ValueError('too many terms')
        return m.fsum(H(m, i, r, n, t) for i in range(int(a), int(b) + 1))
    below = lambda m, x, r, n, t: S(m, max(0, r + n - t), x, r, n, t); above = lambda m, x, r, n, t: S(m, x + 1, min(r, n), r, n, t)
    _('boost_hypergeometric_pdf', H); _('boost_hypergeometric_logpdf', lambda m, *a: m.log(H(m, *a))); _('boost_hypergeometric_cdf', below); _('boost_hypergeometric_logcdf', lambda m, *a: m.log(below(m, *a))); _('boost_hypergeometric_sf', above); _('boost_hypergeometric_hazard', lambda m, *a: H(m, *a)/above(m, *a)); _('boost_hypergeometric_chf', lambda m, *a: -m.log(above(m, *a)))
    _('log_ibeta', lambda m, a, b, x: m.log(I(m, a, b, x))); _('log_ibetac', lambda m, a, b, x: m.log(I(m, b, a, 1 - x)))
_mp = []
def names():
    if not _table: _fill()
    return _table
def improve(kit, name, args, value):
    """value of a special function with all the digits of the format, or None when it cannot be confirmed"""
    f = names().get(name); F = kit.fpa; T = kit.T
    if f is None or isinstance(value, F.Complex) and not (value.real.isfinite() and value.imag.isfinite()) or isinstance(value, F.Number) and not value.isfinite(): return None
    if not _mp:
        from mpmath import MPContext
        _mp.append(MPContext())
    m = _mp[0]; w = max(T.p if T.radix == 2 else 4*T.p, 60) + 40; m.prec = w
    if not f.__code__.co_flags & 4 and len(args) > f.__code__.co_argcount - 1 - len(f.__defaults__ or ()): args = args[:f.__code__.co_argcount - 1 - len(f.__defaults__ or ())]      # mode or policy
    conv = lambda x: m.make_mpf(x._mpf(w + 200)) if isinstance(x, F.Number) else m.mpc(conv(x.real), conv(x.imag)) if isinstance(x, F.Complex) else m.mpf(x)
    def once(p):
        m.prec = p; v = f(m, *[conv(a) for a in args])
        return m.mpc(v) if isinstance(value, F.Complex) else v.real if isinstance(v, m.mpc) and not v.imag else v
    try:
        v = once(w); u = once(w + 60)                                               # two precisions must agree
        if isinstance(value, F.Complex): r = kit.C(T._of(u.real._mpf_), T._of(u.imag._mpf_)); old = conv(value)
        else:
            if isinstance(u, m.mpc): return None
            r = T._of(m.mpf(u)._mpf_); old = conv(value)
        if abs(u - v) > abs(u)*m.mpf(2)**(8 - w + 30) or abs(u - old) > abs(u)*m.mpf('1e-9'): return None
        return r
    except (ArithmeticError, ValueError, TypeError, AttributeError, NotImplementedError, m.NoConvergence): return None
