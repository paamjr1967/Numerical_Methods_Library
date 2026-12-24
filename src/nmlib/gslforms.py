"""Forms of the translated GNU Scientific Library whose use needs several calls of the original interface.

Each entry gives the class, the purpose, the fields with their example values and the program that runs it.
Field types: d real, i integer, u integer >= 0, C complex, s text, V vector, VC complex vector, M matrix, MC complex matrix, VI integer vector,
(a|b|c) choice, f function; a trailing ? marks an optional field.
This file is part of Numerical_Methods_Library, GNU General Public License, version 3 or later."""
import math, re
from .gslrun import g, vec, lst, ivec, cvec, clst, mat, zmat, rows, cmat, crows, perm, plst, arr, zeros, func, rng, ok, Problem, Table, message
FORMS = {}
def F(name, cat, purpose, fields, uses=''):
    def d(f): FORMS[name] = (cat, purpose, fields, uses, f); return f
    return d
RNG = '(mt19937|ranlxs0|ranlxs1|ranlxs2|ranlxd1|ranlxd2|ranlux|ranlux389|cmrg|mrg|taus|taus2|gfsr4|minstd|knuthran|knuthran2002|r250|rand48|zuf|borosh13|coveyou|fishman18|fishman20|fishman2x|knuthran2|lecuyer21|mt19937_1998|mt19937_1999|ran0|ran1|ran2|ran3|rand|random128_bsd|random128_glibc2|random128_libc5|random256_bsd|random256_glibc2|random256_libc5|random32_bsd|random32_glibc2|random32_libc5|random64_bsd|random64_glibc2|random64_libc5|random8_bsd|random8_glibc2|random8_libc5|random_bsd|random_glibc2|random_libc5|randu|ranf|ranmar|slatec|taus113|transputer|tt800|uni|uni32|vax|waterman14)=mt19937; seed:u=1'
def tab(cols, r): return Table(cols.split(), r)
def D1(n=1): return [([0.0], 0) for _ in range(n)]
def val(p): return p[0][0]
def limit(n, top, what='The number of points'):
    if not 1 <= n <= top: raise ValueError('%s must be between 1 and %d' % (what, top))
    return n
# ================================================================ polynomials
@F('gsl_poly_eval', 'C3', 'Value and derivatives of a polynomial c[1] + c[2] x + c[3] x^2 + ...', 'c:V=1 -3 0 2; x:d=1.5; derivatives:u=3', 'gsl_poly_eval_derivs')
def _(c, x, k):
    r = zeros(k + 1); g.gsl_poly_eval_derivs(arr(c), len(c), x, r, k + 1); return {'value': g.gsl_poly_eval(arr(c), len(c), x), 'derivatives of order 0, 1, 2, ...': r[0]}
@F('gsl_poly_complex_eval', 'C3', 'Value of a polynomial with real or complex coefficients for a complex argument', 'c:VC=1 -3 0 2; z:C=1+2i', 'gsl_complex_poly_complex_eval')
def _(c, z):
    b = ([x for q in c for x in (q.real, q.imag)], 0); return {'value': complex(*g.gsl_complex_poly_complex_eval(b, len(c), [z.real, z.imag]))}
@F('gsl_poly_dd_init', 'E1B', 'Interpolating polynomial in divided-difference form: coefficients, value at a point and Taylor coefficients about that point', 'x:V=0 1 2 4; y:V=1 3 2 5; x0:d=1.5', 'gsl_poly_dd_eval, gsl_poly_dd_taylor')
def _(x, y, x0):
    n = same(x, y); dd = zeros(n); ok(g.gsl_poly_dd_init(dd, arr(x), arr(y), n)); c = zeros(n); g.gsl_poly_dd_taylor(c, x0, dd, arr(x), n, zeros(n))
    return {'value': g.gsl_poly_dd_eval(dd, arr(x), n, x0), 'divided differences': dd[0], 'Taylor coefficients about x0': c[0]}
def same(*t):
    n = {len(q) for q in t}
    if len(n) != 1: raise ValueError('The tables must have the same number of values')
    return n.pop()
@F('gsl_poly_dd_hermite_init', 'E1B', 'Hermite interpolating polynomial through given values and first derivatives', 'x:V=1.3 1.6 1.9; y:V=0.6200860 0.4554022 0.2818186; dy:V=-0.5220232 -0.5698959 -0.5811571; x0:d=1.5', 'gsl_poly_dd_eval')
def _(x, y, dy, x0):
    n = same(x, y, dy); dd, z = zeros(2*n), zeros(2*n); ok(g.gsl_poly_dd_hermite_init(dd, z, arr(x), arr(y), arr(dy), n)); return {'value': g.gsl_poly_dd_eval(dd, z, 2*n, x0), 'divided differences': dd[0]}
@F('gsl_poly_solve_quadratic', 'F1A1A', 'Real roots of a x^2 + b x + c = 0', 'a:d=1; b:d=-3; c:d=2')
def _(a, b, c): x, y = D1(2); n = g.gsl_poly_solve_quadratic(a, b, c, x, y); return {'number of real roots': n, 'roots': [val(x), val(y)][:n]}
@F('gsl_poly_complex_solve_quadratic', 'F1A1A', 'Complex roots of a z^2 + b z + c = 0', 'a:d=1; b:d=2; c:d=5')
def _(a, b, c): z = ([0.0]*4, 0); n = g.gsl_poly_complex_solve_quadratic(a, b, c, z, (z[0], 2)); return {'number of roots': n, 'roots': [complex(*z[0][2*i:2*i+2]) for i in range(n)]}
@F('gsl_poly_solve_cubic', 'F1A1A', 'Real roots of x^3 + a x^2 + b x + c = 0', 'a:d=-6; b:d=11; c:d=-6')
def _(a, b, c): p = D1(3); n = g.gsl_poly_solve_cubic(a, b, c, *p); return {'number of real roots': n, 'roots': [val(q) for q in p][:n]}
@F('gsl_poly_complex_solve_cubic', 'F1A1A', 'Complex roots of z^3 + a z^2 + b z + c = 0', 'a:d=0; b:d=0; c:d=-1')
def _(a, b, c): z = ([0.0]*6, 0); n = g.gsl_poly_complex_solve_cubic(a, b, c, z, (z[0], 2), (z[0], 4)); return {'roots': [complex(*z[0][2*i:2*i+2]) for i in range(n)]}
@F('gsl_poly_complex_solve', 'F1A1A', 'All roots of the polynomial a[1] + a[2] x + ... + a[n] x^(n-1) by balanced QR reduction of the companion matrix', 'a:V=-1 0 0 0 0 1', 'gsl_poly_complex_workspace_alloc')
def _(a): n = len(a); z = zeros(2*max(n - 1, 1)); w = g.gsl_poly_complex_workspace_alloc(n); ok(g.gsl_poly_complex_solve(arr(a), n, w, z)); return {'roots': [complex(*z[0][2*i:2*i+2]) for i in range(n - 1)]}
# ================================================================ special functions that need work space
def _math(kind): return {'a': 'characteristic values a', 'b': 'characteristic values b', 'ce': 'angular functions ce', 'se': 'angular functions se'}[kind]
for _k in ('a', 'b'):
    @F('gsl_sf_mathieu_%s_array' % _k, 'C17', 'Table of the %s of the Mathieu functions' % _math(_k), 'order_min:u=%d; order_max:u=5; q:d=2' % (_k == 'b'), 'gsl_sf_mathieu_alloc')
    def _(n0, n1, q, k=_k):
        limit(n1 + 1, 200, 'The order'); r = zeros(n1 - n0 + 1); ok(getattr(g, 'gsl_sf_mathieu_%s_array' % k)(n0, n1, q, g.gsl_sf_mathieu_alloc(n1 + 1, max(q, 20.0)), r)); return {'table': tab('order value', zip(range(n0, n1 + 1), r[0]))}
for _k in ('ce', 'se'):
    @F('gsl_sf_mathieu_%s_array' % _k, 'C17', 'Table of the %s(q, x) of Mathieu for successive orders' % _math(_k), 'order_min:u=%d; order_max:u=5; q:d=2; x:d=0.5' % (_k == 'se'), 'gsl_sf_mathieu_alloc')
    def _(n0, n1, q, x, k=_k):
        limit(n1 + 1, 200, 'The order'); r = zeros(n1 - n0 + 1); ok(getattr(g, 'gsl_sf_mathieu_%s_array' % k)(n0, n1, q, x, g.gsl_sf_mathieu_alloc(n1 + 1, max(q, 20.0)), r)); return {'table': tab('order value', zip(range(n0, n1 + 1), r[0]))}
for _k in ('Mc', 'Ms'):
    @F('gsl_sf_mathieu_%s_array' % _k, 'C17', 'Table of the radial Mathieu functions %s of kind 1 or 2 for successive orders' % _k, 'kind:u=1; order_min:u=%d; order_max:u=5; q:d=2; x:d=0.5' % (_k == 'Ms'), 'gsl_sf_mathieu_alloc')
    def _(j, n0, n1, q, x, k=_k):
        limit(n1 + 1, 200, 'The order'); r = zeros(n1 - n0 + 1); ok(getattr(g, 'gsl_sf_mathieu_%s_array' % k)(j, n0, n1, q, x, g.gsl_sf_mathieu_alloc(n1 + 1, max(q, 20.0)), r)); return {'table': tab('order value', zip(range(n0, n1 + 1), r[0]))}
@F('gsl_sf_legendre_array', 'C9', 'Table of the associated Legendre functions P_l^m(x) for all 0 <= m <= l <= lmax, with the chosen normalization', 'normalization:(Schmidt|spherical harmonics|full|none)=none; lmax:u=4; x:d=0.5', 'gsl_sf_legendre_array_n, gsl_sf_legendre_array_index')
def _(nm, L, x):
    limit(L + 1, 151, 'lmax + 1'); r = zeros(g.gsl_sf_legendre_array_n(L)); ok(g.gsl_sf_legendre_array(['Schmidt', 'spherical harmonics', 'full', 'none'].index(nm), L, x, r))
    return {'table': tab('l m P', [(l, m, r[0][g.gsl_sf_legendre_array_index(l, m)]) for l in range(L + 1) for m in range(l + 1)])}
_ALF = ['Schmidt', 'spherical harmonics', 'full', 'none']
def _alf(nm, L, x, f, k):
    limit(L + 1, 151, 'lmax + 1'); n = g.gsl_sf_alf_array_size(L, L); r = [zeros(n) for _ in range(k)]; ok(g.gsl_sf_alf_precompute(_ALF.index(nm), L, L, 0, r[0])); ok(f(L, L, x, *r)); return [(l, m) + tuple(q[0][g.gsl_sf_alf_array_index(l, m, L)] for q in r) for l in range(L + 1) for m in range(l + 1)]
@F('gsl_sf_alf_deriv2_array', 'C9', 'Associated Legendre functions with their first and second derivatives with respect to x, for all 0 <= m <= l <= lmax', 'normalization:(Schmidt|spherical harmonics|full|none)=none; lmax:u=4; x:d=0.5', 'gsl_sf_alf_precompute, gsl_sf_alf_array, gsl_sf_alf_deriv_array')
def _(nm, L, x): return {'table': tab('l m P dP/dx d2P/dx2', _alf(nm, L, x, g.gsl_sf_alf_deriv2_array, 3))}
@F('gsl_sf_alf_vsh2_array', 'C9', 'Associated Legendre functions scaled for vector spherical harmonics, with derivatives with respect to the angle', 'normalization:(Schmidt|spherical harmonics|full|none)=spherical harmonics; lmax:u=4; x:d=0.5', 'gsl_sf_alf_precompute, gsl_sf_alf_vsh_array')
def _(nm, L, x): return {'table': tab('l m P/sin dP/dtheta d2P/dtheta2', _alf(nm, L, x, g.gsl_sf_alf_vsh2_array, 3))}
@F('gsl_sf_bessel_sequence_Jnu_e', 'C10A3', 'Bessel function J_nu(x) of real order for an increasing list of arguments', 'nu:d=0.5; x:V=0.5 1 1.5 2 3 4')
def _(nu, x): v = arr(x); ok(g.gsl_sf_bessel_sequence_Jnu_e(nu, 0, len(x), v)); return {'table': tab('x J', zip(x, v[0]))}
# ================================================================ linear algebra
def lu(A): n = len(A); a = mat(A); p = g.gsl_permutation_alloc(a.size1); s = ([0], 0); ok(g.gsl_linalg_LU_decomp(a, p, s)); return a, p, s[0][0]
def square(A):
    if len(A) != len(A[0]): raise ValueError('The matrix must be square')
    return len(A)
@F('gsl_linalg_LU_solve', 'D2A1', 'Solution of A x = b by LU factorization with partial pivoting, with iterative improvement, determinant and inverse', 'A:M=0.18 0.60 0.57 0.96/0.41 0.24 0.99 0.58/0.14 0.30 0.97 0.66/0.51 0.13 0.19 0.85; b:V=1 2 3 4', 'gsl_linalg_LU_decomp, gsl_linalg_LU_refine, gsl_linalg_LU_invert, gsl_linalg_LU_det, gsl_linalg_LU_lndet')
def _(A, b):
    n = square(A); same(A, b); a, p, s = lu(A); x = vec(b); B = vec(b); ok(g.gsl_linalg_LU_solve(a, p, B, x)); g.gsl_linalg_LU_refine(mat(A), a, p, B, x, vec(b)); v = zmat(n, n); g.gsl_linalg_LU_invert(a, p, v)
    return {'x': lst(x), 'determinant': g.gsl_linalg_LU_det(a, s), 'log |determinant|': g.gsl_linalg_LU_lndet(a), 'inverse': rows(v), 'LU factors': rows(a), 'permutation': plst(p), 'sign of the permutation': s}
@F('gsl_linalg_complex_LU_solve', 'D2C1', 'Solution of a complex system A x = b by LU factorization, with determinant and inverse', 'A:MC=1+i 2 0/3 4-i 1/0 1 2i; b:VC=1 2i 3', 'gsl_linalg_complex_LU_decomp, gsl_linalg_complex_LU_refine, gsl_linalg_complex_LU_invert, gsl_linalg_complex_LU_det')
def _(A, b):
    n = square(A); same(A, b); a = cmat(A); p = g.gsl_permutation_alloc(n); s = ([0], 0); ok(g.gsl_linalg_complex_LU_decomp(a, p, s)); x = cvec(b); B = cvec(b); ok(g.gsl_linalg_complex_LU_solve(a, p, B, x)); g.gsl_linalg_complex_LU_refine(cmat(A), a, p, B, x, cvec(b)); v = cmat([], n, n); g.gsl_linalg_complex_LU_invert(a, p, v)
    return {'x': clst(x), 'determinant': complex(*g.gsl_linalg_complex_LU_det(a, s[0][0])), 'inverse': crows(v), 'LU factors': crows(a), 'permutation': plst(p)}
@F('gsl_linalg_QR_lssolve', 'D9', 'Least-squares solution of A x = b by QR factorization, with the factors Q and R', 'A:M=1 1/1 2/1 3/1 4; b:V=6 5 7 10', 'gsl_linalg_QR_decomp, gsl_linalg_QR_unpack, gsl_linalg_QR_solve, gsl_linalg_QR_rcond')
def _(A, b):
    a = mat(A); m, n = a.size1, a.size2; same(A, b)
    if m < n: raise ValueError('The matrix needs at least as many rows as columns')
    t = vec([0.0]*min(m, n)); ok(g.gsl_linalg_QR_decomp(a, t)); x = vec([0.0]*n); r = vec([0.0]*m); ok(g.gsl_linalg_QR_lssolve(a, t, vec(b), x, r)); q, R = zmat(m, m), zmat(m, n); g.gsl_linalg_QR_unpack(a, t, q, R); c = D1()[0]; g.gsl_linalg_QR_rcond(a, c, vec([0.0]*3*n))
    return {'x': lst(x), 'residual': lst(r), 'residual norm': g.gsl_blas_dnrm2(r), 'reciprocal condition number of R': val(c), 'Q': rows(q), 'R': rows(R)}
@F('gsl_linalg_complex_QR_lssolve', 'D9', 'Least-squares solution of a complex system by QR factorization', 'A:MC=1 i/2 1/1+i 3; b:VC=1 2 3i', 'gsl_linalg_complex_QR_decomp')
def _(A, b): a = cmat(A); m, n = a.size1, a.size2; same(A, b); t = cvec([0]*min(m, n)); ok(g.gsl_linalg_complex_QR_decomp(a, t)); x = cvec([0]*n); r = cvec([0]*m); ok(g.gsl_linalg_complex_QR_lssolve(a, t, cvec(b), x, r)); return {'x': clst(x), 'residual': clst(r)}
@F('gsl_linalg_QRPT_lssolve', 'D9', 'Least-squares solution by QR factorization with column pivoting, A P = Q R, with the numerical rank', 'A:M=1 2 3/4 5 6/7 8 10/1 0 1; b:V=1 2 3 4', 'gsl_linalg_QRPT_decomp2, gsl_linalg_QRPT_rank')
def _(A, b):
    a = mat(A); m, n = a.size1, a.size2; same(A, b); q, r = zmat(m, m), zmat(m, n); t = vec([0.0]*min(m, n)); p = g.gsl_permutation_alloc(n); s = ([0], 0); ok(g.gsl_linalg_QRPT_decomp2(a, q, r, t, p, s, vec([0.0]*n)))
    a = mat(A); ok(g.gsl_linalg_QRPT_decomp(a, t, p, s, vec([0.0]*n))); x = vec([0.0]*n); e = vec([0.0]*m); ok(g.gsl_linalg_QRPT_lssolve(a, t, p, vec(b), x, e)); return {'x': lst(x), 'residual': lst(e), 'rank': g.gsl_linalg_QRPT_rank(a, -1.0), 'permutation': plst(p), 'Q': rows(q), 'R': rows(r)}
@F('gsl_linalg_COD_lssolve', 'D9', 'Minimum-norm least-squares solution by complete orthogonal decomposition, also for rank-deficient matrices', 'A:M=1 2 3/4 5 9/7 8 15/1 0 1; b:V=1 2 3 4', 'gsl_linalg_COD_decomp, gsl_linalg_COD_unpack')
def _(A, b):
    a = mat(A); m, n = a.size1, a.size2; same(A, b); k = min(m, n); q, z = vec([0.0]*k), vec([0.0]*k); p = g.gsl_permutation_alloc(n); rk = ([0], 0); w = vec([0.0]*n); ok(g.gsl_linalg_COD_decomp(a, q, z, p, rk, w)); x, r = vec([0.0]*n), vec([0.0]*m); ok(g.gsl_linalg_COD_lssolve(a, q, z, p, rk[0][0], vec(b), x, r))
    Q, R, Z = zmat(m, m), zmat(m, n), zmat(n, n); g.gsl_linalg_COD_unpack(a, q, z, rk[0][0], Q, R, Z); return {'x': lst(x), 'residual': lst(r), 'rank': rk[0][0], 'permutation': plst(p), 'Q': rows(Q), 'R': rows(R), 'Z': rows(Z)}
for _k, _t in (('LQ', 'L Q'), ('QL', 'Q L')):
    @F('gsl_linalg_%s_decomp' % _k, 'D5', 'Factorization A = %s of a general matrix' % _t, 'A:M=%s' % ('1 2 3/4 5 7' if _k == 'LQ' else '1 2/3 4/5 7'), 'gsl_linalg_%s_unpack' % _k)
    def _(A, k=_k):
        a = mat(A); m, n = a.size1, a.size2; t = vec([0.0]*(min(m, n) if k == 'LQ' else n)); ok(getattr(g, 'gsl_linalg_%s_decomp' % k)(a, t)); q, l = (zmat(n, n) if k == 'LQ' else zmat(m, m)), zmat(m, n); ok(getattr(g, 'gsl_linalg_%s_unpack' % k)(a, t, q, l)); return {'Q': rows(q), 'L': rows(l)}
@F('gsl_linalg_SV_solve', 'D6', 'Singular value decomposition A = U S V^T, least-squares solution of A x = b, rank and condition number', 'A:M=1 2 3/4 5 6/7 8 10/1 0 1; b:V=1 2 3 4; method:(Golub-Reinsch|modified Golub-Reinsch|Jacobi)=Golub-Reinsch', 'gsl_linalg_SV_decomp, gsl_linalg_SV_decomp_mod, gsl_linalg_SV_decomp_jacobi, gsl_linalg_SV_leverage')
def _(A, b, k):
    u = mat(A); m, n = u.size1, u.size2; same(A, b)
    if m < n: raise ValueError('The matrix needs at least as many rows as columns')
    v, s, w = zmat(n, n), vec([0.0]*n), vec([0.0]*n); ok(g.gsl_linalg_SV_decomp_jacobi(u, v, s) if k == 'Jacobi' else g.gsl_linalg_SV_decomp(u, v, s, w) if k[0] == 'G' else g.gsl_linalg_SV_decomp_mod(u, zmat(n, n), v, s, w)); x = vec([0.0]*n); ok(g.gsl_linalg_SV_solve(u, v, s, vec(b), x)); S = lst(s); h = vec([0.0]*m); g.gsl_linalg_SV_leverage(u, h)
    return {'x': lst(x), 'singular values': S, 'condition number': S[0]/S[-1] if S[-1] else math.inf, 'rank': sum(q > S[0]*max(m, n)*2.2e-16 for q in S), 'leverages': lst(h), 'U': rows(u), 'V': rows(v)}
@F('gsl_linalg_cholesky_solve', 'D2B1B', 'Solution of A x = b for a symmetric positive definite matrix by Cholesky factorization, with inverse and condition number', 'A:M=4 1 0/1 3 1/0 1 2; b:V=1 2 3', 'gsl_linalg_cholesky_decomp1, gsl_linalg_cholesky_invert, gsl_linalg_cholesky_rcond')
def _(A, b):
    n = square(A); same(A, b); a = mat(A); ok(g.gsl_linalg_cholesky_decomp1(a)); x = vec([0.0]*n); g.gsl_linalg_cholesky_solve(a, vec(b), x); c = D1()[0]; g.gsl_linalg_cholesky_rcond(a, c, vec([0.0]*3*n)); L = [[q if j <= i else 0.0 for j, q in enumerate(r)] for i, r in enumerate(rows(a))]; g.gsl_linalg_cholesky_invert(a)
    return {'x': lst(x), 'reciprocal condition number': val(c), 'L': L, 'inverse': rows(a)}
@F('gsl_linalg_complex_cholesky_solve', 'D2D1B', 'Solution of A x = b for a Hermitian positive definite matrix by Cholesky factorization', 'A:MC=4 1+i 0/1-i 3 1/0 1 2; b:VC=1 2i 3', 'gsl_linalg_complex_cholesky_decomp, gsl_linalg_complex_cholesky_invert')
def _(A, b): n = square(A); same(A, b); a = cmat(A); ok(g.gsl_linalg_complex_cholesky_decomp(a)); x = cvec([0]*n); g.gsl_linalg_complex_cholesky_solve(a, cvec(b), x); g.gsl_linalg_complex_cholesky_invert(a); return {'x': clst(x), 'inverse': crows(a)}
@F('gsl_linalg_pcholesky_solve', 'D2B1B', 'Solution of a symmetric system by pivoted Cholesky factorization P A P^T = L D L^T', 'A:M=4 1 0/1 3 1/0 1 2; b:V=1 2 3', 'gsl_linalg_pcholesky_decomp, gsl_linalg_pcholesky_invert, gsl_linalg_pcholesky_rcond')
def _(A, b): n = square(A); same(A, b); a = mat(A); p = g.gsl_permutation_alloc(n); ok(g.gsl_linalg_pcholesky_decomp(a, p)); x = vec([0.0]*n); g.gsl_linalg_pcholesky_solve(a, p, vec(b), x); v = zmat(n, n); g.gsl_linalg_pcholesky_invert(a, p, v); c = D1()[0]; g.gsl_linalg_pcholesky_rcond(a, p, c, vec([0.0]*3*n)); return {'x': lst(x), 'reciprocal condition number': val(c), 'permutation': plst(p), 'inverse': rows(v), 'factors': rows(a)}
@F('gsl_linalg_mcholesky_solve', 'D2B1A', 'Solution with the modified Cholesky factorization of a symmetric matrix that may be indefinite: P (A + E) P^T = L D L^T', 'A:M=1 2 0/2 1 1/0 1 2; b:V=1 2 3', 'gsl_linalg_mcholesky_decomp')
def _(A, b): n = square(A); same(A, b); a = mat(A); p = g.gsl_permutation_alloc(n); e = vec([0.0]*n); ok(g.gsl_linalg_mcholesky_decomp(a, p, e)); x = vec([0.0]*n); g.gsl_linalg_mcholesky_solve(a, p, vec(b), x); return {'x': lst(x), 'perturbation E (diagonal)': lst(e), 'permutation': plst(p), 'factors': rows(a)}
@F('gsl_linalg_ldlt_solve', 'D2B1A', 'Solution of a symmetric system by the factorization A = L D L^T without pivoting', 'A:M=4 1 0/1 3 1/0 1 2; b:V=1 2 3', 'gsl_linalg_ldlt_decomp, gsl_linalg_ldlt_rcond')
def _(A, b): n = square(A); same(A, b); a = mat(A); ok(g.gsl_linalg_ldlt_decomp(a)); x = vec([0.0]*n); ok(g.gsl_linalg_ldlt_solve(a, vec(b), x)); c = D1()[0]; g.gsl_linalg_ldlt_rcond(a, c, vec([0.0]*3*n)); r = rows(a); return {'x': lst(x), 'reciprocal condition number': val(c), 'D': [r[i][i] for i in range(n)], 'L': [[r[i][j] if j < i else float(i == j) for j in range(n)] for i in range(n)]}
def band(A, kl, ku=0, extra=0): n = len(A); return mat([[A[i + k - ku][i] if 0 <= i + k - ku < n else 0.0 for k in range(kl + ku + 1)] for i in range(n)]) if not extra else None
def width(A): n = len(A); return max([i - j for i in range(n) for j in range(n) if A[i][j]] + [0]), max([j - i for i in range(n) for j in range(n) if A[i][j]] + [0])
@F('gsl_linalg_cholesky_band_solve', 'D2B2', 'Solution of a symmetric positive definite band system by Cholesky factorization. The full matrix is typed; its bandwidth is found automatically', 'A:M=4 1 0 0/1 4 1 0/0 1 4 1/0 0 1 4; b:V=1 2 3 4', 'gsl_linalg_cholesky_band_decomp, gsl_linalg_cholesky_band_rcond, gsl_linalg_cholesky_band_invert')
def _(A, b):
    n = square(A); same(A, b); p = width(A)[0]; a = band(A, p); ok(g.gsl_linalg_cholesky_band_decomp(a)); x = vec([0.0]*n); g.gsl_linalg_cholesky_band_solve(a, vec(b), x); c = D1()[0]; g.gsl_linalg_cholesky_band_rcond(a, c, vec([0.0]*3*n)); v = zmat(n, n); g.gsl_linalg_cholesky_band_invert(a, v); return {'x': lst(x), 'bandwidth': p, 'reciprocal condition number': val(c), 'inverse': rows(v), 'band factor': rows(a)}
@F('gsl_linalg_ldlt_band_solve', 'D2B2', 'Solution of a symmetric band system by the factorization A = L D L^T. The full matrix is typed; its bandwidth is found automatically', 'A:M=4 1 0 0/1 4 1 0/0 1 4 1/0 0 1 4; b:V=1 2 3 4', 'gsl_linalg_ldlt_band_decomp, gsl_linalg_ldlt_band_unpack')
def _(A, b): n = square(A); same(A, b); p = width(A)[0]; a = band(A, p); ok(g.gsl_linalg_ldlt_band_decomp(a)); x = vec([0.0]*n); g.gsl_linalg_ldlt_band_solve(a, vec(b), x); L, d = zmat(n, n), vec([0.0]*n); g.gsl_linalg_ldlt_band_unpack(a, L, d); return {'x': lst(x), 'bandwidth': p, 'D': lst(d), 'L': rows(L)}
@F('gsl_linalg_LU_band_solve', 'D2A2', 'Solution of a general band system by LU factorization with partial pivoting. The full matrix is typed; its bandwidths are found automatically', 'A:M=4 1 0 0/2 4 1 0/0 2 4 1/0 0 2 4; b:V=1 2 3 4', 'gsl_linalg_LU_band_decomp, gsl_linalg_LU_band_unpack')
def _(A, b):
    n = square(A); same(A, b); lb, ub = width(A); s = 2*lb + ub + 1; a = mat([[0.0]*lb + [A[i + k][i] if 0 <= i + k < n else 0.0 for k in range(-ub, lb + 1)] for i in range(n)]); p = g.gsl_vector_uint_alloc(n); ok(g.gsl_linalg_LU_band_decomp(n, lb, ub, a, p)); x = vec([0.0]*n); g.gsl_linalg_LU_band_solve(lb, ub, a, p, vec(b), x); L, U = zmat(n, n), zmat(n, n); g.gsl_linalg_LU_band_unpack(n, lb, ub, a, p, L, U); return {'x': lst(x), 'lower bandwidth': lb, 'upper bandwidth': ub, 'L': rows(L), 'U': rows(U)}
@F('gsl_linalg_solve_tridiag', 'D2A2A', 'Solution of a tridiagonal or cyclic tridiagonal system. The diagonals above and below have n - 1 values, or n for the cyclic system', 'system:(general|symmetric|cyclic|symmetric cyclic)=general; diagonal:V=4 4 4 4; above:V=1 1 1; below:V=1 1 1; b:V=1 2 3 4', 'gsl_linalg_solve_symm_tridiag, gsl_linalg_solve_cyc_tridiag, gsl_linalg_solve_symm_cyc_tridiag')
def _(k, d, e, f, b):
    n = same(d, b); m = n if 'cyclic' in k else n - 1
    if len(e) != m or ('symm' not in k and len(f) != m): raise ValueError('The other diagonals need %d values' % m)
    x = vec([0.0]*n); D, E, B = vec(d), vec(e), vec(b); ok(g.gsl_linalg_solve_tridiag(D, E, vec(f), B, x) if k == 'general' else g.gsl_linalg_solve_symm_tridiag(D, E, B, x) if k == 'symmetric' else g.gsl_linalg_solve_cyc_tridiag(D, E, vec(f), B, x) if k == 'cyclic' else g.gsl_linalg_solve_symm_cyc_tridiag(D, E, B, x)); return {'x': lst(x)}
@F('gsl_linalg_HH_solve', 'D2A1', 'Solution of A x = b by Householder transformations', 'A:M=4 -2 1/-2 4 -2/1 -2 4; b:V=11 -16 17')
def _(A, b): n = square(A); same(A, b); x = vec([0.0]*n); ok(g.gsl_linalg_HH_solve(mat(A), vec(b), x)); return {'x': lst(x)}
@F('gsl_linalg_symmtd_decomp', 'D4C1B1', 'Reduction of a symmetric matrix to tridiagonal form A = Q T Q^T', 'A:M=4 1 2/1 3 0/2 0 5', 'gsl_linalg_symmtd_unpack')
def _(A): n = square(A); a = mat(A); t = vec([0.0]*(n - 1)); ok(g.gsl_linalg_symmtd_decomp(a, t)); q, d, s = zmat(n, n), vec([0.0]*n), vec([0.0]*(n - 1)); g.gsl_linalg_symmtd_unpack(a, t, q, d, s); return {'diagonal of T': lst(d), 'subdiagonal of T': lst(s), 'Q': rows(q)}
@F('gsl_linalg_hermtd_decomp', 'D4C1B1', 'Reduction of a Hermitian matrix to real tridiagonal form A = U T U^H', 'A:MC=4 1+i 2/1-i 3 i/2 -i 5', 'gsl_linalg_hermtd_unpack')
def _(A): n = square(A); a = cmat(A); t = cvec([0]*(n - 1)); ok(g.gsl_linalg_hermtd_decomp(a, t)); u, d, s = cmat([], n, n), vec([0.0]*n), vec([0.0]*(n - 1)); g.gsl_linalg_hermtd_unpack(a, t, u, d, s); return {'diagonal of T': lst(d), 'subdiagonal of T': lst(s), 'U': crows(u)}
@F('gsl_linalg_hessenberg_decomp', 'D4C1B2', 'Reduction of a general matrix to upper Hessenberg form A = U H U^T', 'A:M=1 2 3 4/5 6 7 8/9 1 2 3/4 5 6 8', 'gsl_linalg_hessenberg_unpack, gsl_linalg_hessenberg_set_zero')
def _(A): n = square(A); a = mat(A); t = vec([0.0]*n); ok(g.gsl_linalg_hessenberg_decomp(a, t)); u = zmat(n, n); g.gsl_linalg_hessenberg_unpack(a, t, u); g.gsl_linalg_hessenberg_set_zero(a); return {'H': rows(a), 'U': rows(u)}
@F('gsl_linalg_hesstri_decomp', 'D4C1B3', 'Reduction of a pair of matrices to Hessenberg-triangular form A = U H V^T, B = U R V^T', 'A:M=1 2 3/4 5 6/7 8 10; B:M=2 1 0/1 3 1/0 1 4')
def _(A, B): n = square(A); same(A, B); a, b, u, v = mat(A), mat(B), zmat(n, n), zmat(n, n); ok(g.gsl_linalg_hesstri_decomp(a, b, u, v, vec([0.0]*n))); return {'H': rows(a), 'R': rows(b), 'U': rows(u), 'V': rows(v)}
@F('gsl_linalg_bidiag_decomp', 'D6', 'Reduction of a matrix (rows >= columns) to bidiagonal form A = U B V^T', 'A:M=1 2 3/4 5 6/7 8 10/1 0 1', 'gsl_linalg_bidiag_unpack')
def _(A):
    a = mat(A); m, n = a.size1, a.size2; tu, tv = vec([0.0]*n), vec([0.0]*max(n - 1, 1)); ok(g.gsl_linalg_bidiag_decomp(a, tu, tv)); u, v, d, s = zmat(m, n), zmat(n, n), vec([0.0]*n), vec([0.0]*max(n - 1, 1)); ok(g.gsl_linalg_bidiag_unpack(a, tu, u, tv, v, d, s)); return {'diagonal of B': lst(d), 'superdiagonal of B': lst(s), 'U': rows(u), 'V': rows(v)}
@F('gsl_linalg_balance_matrix', 'D4C1A', 'Balancing of a matrix by a diagonal similarity transformation, to improve eigenvalues', 'A:M=1 100 10000/0.01 1 100/0.0001 0.01 1')
def _(A): a = mat(A); d = vec([0.0]*square(A)); ok(g.gsl_linalg_balance_matrix(a, d)); return {'balanced matrix': rows(a), 'D': lst(d)}
@F('gsl_linalg_tri_invert', 'D2A3', 'Inverse and reciprocal condition number of a triangular matrix', 'triangle:(upper|lower)=upper; A:M=4 1 2/0 3 1/0 0 5', 'gsl_linalg_tri_rcond')
def _(k, A): n = square(A); u = 121 if k == 'upper' else 122; a = mat([[x if (j >= i if u == 121 else j <= i) else 0.0 for j, x in enumerate(r)] for i, r in enumerate(A)]); c = D1()[0]; g.gsl_linalg_tri_rcond(u, a, c, vec([0.0]*3*n)); ok(g.gsl_linalg_tri_invert(u, 131, a)); return {'inverse': rows(a), 'reciprocal condition number': val(c)}
@F('gsl_linalg_givens', 'D1A8', 'Givens rotation that turns (a, b) into (r, 0)', 'a:d=3; b:d=4')
def _(a, b): c, s = D1(2); g.gsl_linalg_givens(a, b, c, s); return {'c': val(c), 's': val(s), 'r': val(c)*a - val(s)*b}
@F('gsl_linalg_householder_transform', 'D1B10', 'Householder transformation H = I - tau v v^T that turns a vector into a multiple of the first unit vector', 'x:V=3 4 12')
def _(x): v = vec(x); t = g.gsl_linalg_householder_transform(v); r = lst(v); return {'tau': t, 'transformed first element': r[0], 'v': [1.0] + r[1:]}
# ================================================================ eigenvalues
SORT = 'sort:(value ascending|value descending|magnitude ascending|magnitude descending)=value ascending'
def _so(k): return ['value ascending', 'value descending', 'magnitude ascending', 'magnitude descending'].index(k)
@F('gsl_eigen_symmv', 'D4A1', 'Eigenvalues and eigenvectors of a real symmetric matrix', 'A:M=1 0.5 0.3333333333 0.25/0.5 0.3333333333 0.25 0.2/0.3333333333 0.25 0.2 0.1666666667/0.25 0.2 0.1666666667 0.1428571429; ' + SORT, 'gsl_eigen_symmv_sort, gsl_eigen_symmv_alloc')
def _(A, k): n = square(A); e, v = vec([0.0]*n), zmat(n, n); ok(g.gsl_eigen_symmv(mat(A), e, v, g.gsl_eigen_symmv_alloc(n))); g.gsl_eigen_symmv_sort(e, v, _so(k)); return {'eigenvalues': lst(e), 'eigenvectors (columns)': rows(v)}
@F('gsl_eigen_symm', 'D4A1', 'Eigenvalues of a real symmetric matrix', 'A:M=4 1 2/1 3 0/2 0 5', 'gsl_eigen_symm_alloc')
def _(A): n = square(A); e = vec([0.0]*n); ok(g.gsl_eigen_symm(mat(A), e, g.gsl_eigen_symm_alloc(n))); return {'eigenvalues': sorted(lst(e))}
@F('gsl_eigen_hermv', 'D4A3', 'Eigenvalues and eigenvectors of a complex Hermitian matrix', 'A:MC=4 1+i 2/1-i 3 i/2 -i 5; ' + SORT, 'gsl_eigen_hermv_sort, gsl_eigen_hermv_alloc')
def _(A, k): n = square(A); e, v = vec([0.0]*n), cmat([], n, n); ok(g.gsl_eigen_hermv(cmat(A), e, v, g.gsl_eigen_hermv_alloc(n))); g.gsl_eigen_hermv_sort(e, v, _so(k)); return {'eigenvalues': lst(e), 'eigenvectors (columns)': crows(v)}
@F('gsl_eigen_herm', 'D4A3', 'Eigenvalues of a complex Hermitian matrix', 'A:MC=4 1+i 2/1-i 3 i/2 -i 5', 'gsl_eigen_herm_alloc')
def _(A): n = square(A); e = vec([0.0]*n); ok(g.gsl_eigen_herm(cmat(A), e, g.gsl_eigen_herm_alloc(n))); return {'eigenvalues': sorted(lst(e))}
@F('gsl_eigen_nonsymmv', 'D4A2', 'Eigenvalues and eigenvectors of a real nonsymmetric matrix', 'A:M=-1 1 -1 1/-8 4 -2 1/27 9 3 1/64 16 4 1; sort:(magnitude ascending|magnitude descending)=magnitude descending', 'gsl_eigen_nonsymmv_sort, gsl_eigen_nonsymmv_alloc')
def _(A, k): n = square(A); e, v = cvec([0]*n), cmat([], n, n); ok(g.gsl_eigen_nonsymmv(mat(A), e, v, g.gsl_eigen_nonsymmv_alloc(n))); g.gsl_eigen_nonsymmv_sort(e, v, _so(k)); return {'eigenvalues': clst(e), 'eigenvectors (columns)': crows(v)}
@F('gsl_eigen_nonsymm', 'D4A2', 'Eigenvalues and Schur form A = Z T Z^T of a real nonsymmetric matrix', 'A:M=1 2 3/4 5 6/7 8 10', 'gsl_eigen_nonsymm_Z, gsl_eigen_nonsymm_params')
def _(A): n = square(A); a, e, z, w = mat(A), cvec([0]*n), zmat(n, n), g.gsl_eigen_nonsymm_alloc(n); g.gsl_eigen_nonsymm_params(1, 0, w); ok(g.gsl_eigen_nonsymm_Z(a, e, z, w)); return {'eigenvalues': clst(e), 'T': rows(a), 'Z': rows(z)}
@F('gsl_eigen_gensymmv', 'D4B1', 'Generalized eigenproblem A x = lambda B x with A symmetric and B symmetric positive definite', 'A:M=4 1 2/1 3 0/2 0 5; B:M=2 1 0/1 3 1/0 1 4; ' + SORT, 'gsl_eigen_gensymmv_sort, gsl_eigen_gensymmv_alloc')
def _(A, B, k): n = square(A); same(A, B); e, v = vec([0.0]*n), zmat(n, n); ok(g.gsl_eigen_gensymmv(mat(A), mat(B), e, v, g.gsl_eigen_gensymmv_alloc(n))); g.gsl_eigen_gensymmv_sort(e, v, _so(k)); return {'eigenvalues': lst(e), 'eigenvectors (columns)': rows(v)}
@F('gsl_eigen_genhermv', 'D4B4', 'Generalized eigenproblem A x = lambda B x with A Hermitian and B Hermitian positive definite', 'A:MC=4 1+i 2/1-i 3 i/2 -i 5; B:MC=2 i 0/-i 3 1/0 1 4; ' + SORT, 'gsl_eigen_genhermv_sort, gsl_eigen_genhermv_alloc')
def _(A, B, k): n = square(A); same(A, B); e, v = vec([0.0]*n), cmat([], n, n); ok(g.gsl_eigen_genhermv(cmat(A), cmat(B), e, v, g.gsl_eigen_genhermv_alloc(n))); g.gsl_eigen_genhermv_sort(e, v, _so(k)); return {'eigenvalues': lst(e), 'eigenvectors (columns)': crows(v)}
@F('gsl_eigen_genv', 'D4B2', 'Generalized eigenproblem A x = lambda B x for real nonsymmetric matrices, lambda = alpha / beta', 'A:M=1 2 3/4 5 6/7 8 10; B:M=2 1 0/1 3 1/0 1 4; sort:(magnitude ascending|magnitude descending)=magnitude descending', 'gsl_eigen_genv_sort, gsl_eigen_genv_alloc')
def _(A, B, k):
    n = square(A); same(A, B); a, b, v = cvec([0]*n), vec([0.0]*n), cmat([], n, n); ok(g.gsl_eigen_genv(mat(A), mat(B), a, b, v, g.gsl_eigen_genv_alloc(n))); g.gsl_eigen_genv_sort(a, b, v, _so(k)); al, be = clst(a), lst(b); return {'eigenvalues': [x/y if y else complex(math.inf, 0) for x, y in zip(al, be)], 'alpha': al, 'beta': be, 'eigenvectors (columns)': crows(v)}
@F('gsl_eigen_gen', 'D4B2', 'Generalized eigenvalues and Schur decomposition A = Q S Z^T, B = Q T Z^T of a pair of real matrices', 'A:M=1 2 3/4 5 6/7 8 10; B:M=2 1 0/1 3 1/0 1 4', 'gsl_eigen_gen_QZ, gsl_eigen_gen_params')
def _(A, B): n = square(A); same(A, B); a, b = mat(A), mat(B); al, be, q, z, w = cvec([0]*n), vec([0.0]*n), zmat(n, n), zmat(n, n), g.gsl_eigen_gen_alloc(n); g.gsl_eigen_gen_params(1, 1, 0, w); ok(g.gsl_eigen_gen_QZ(a, b, al, be, q, z, w)); return {'alpha': clst(al), 'beta': lst(be), 'S': rows(a), 'T': rows(b), 'Q': rows(q), 'Z': rows(z)}
# ================================================================ sparse matrices
def sp(t, n, m):
    a = g.gsl_spmatrix_alloc(n, m)
    for q in t:
        if len(q) != 3: raise ValueError('Each row needs row, column and value')
        i, j = int(q[0]) - 1, int(q[1]) - 1
        if not (0 <= i < n and 0 <= j < m): raise ValueError('Position (%d, %d) is outside the matrix' % (i + 1, j + 1))
        g.gsl_spmatrix_set(a, i, j, float(q[2]))
    return a
def trip(a):
    d = zmat(a.size1, a.size2); g.gsl_spmatrix_sp2d(d, a); return Table(['row', 'column', 'value'], [(i + 1, j + 1, x) for i, r in enumerate(rows(d)) for j, x in enumerate(r) if x])
@F('gsl_splinalg_itersolve', 'D2A4', 'Iterative solution of a sparse system A x = b by GMRES. The matrix is given by its nonzero elements: row, column, value', 'A:M=1 1 4/1 2 -1/2 1 -1/2 2 4/2 3 -1/3 2 -1/3 3 4/3 4 -1/4 3 -1/4 4 4; b:V=1 2 3 4; tolerance:d=1e-10; iterations:u=50', 'gsl_splinalg_itersolve_alloc, gsl_splinalg_itersolve_iterate, gsl_spmatrix_compress')
def _(A, b, tol, mx):
    n = len(b); limit(n, 400, 'The number of unknowns'); c = g.gsl_spmatrix_compress(sp(A, n, n), 1); w = g.gsl_splinalg_itersolve_alloc(g.gsl_splinalg_itersolve_gmres, n, 0); x = vec([0.0]*n); h = []
    for k in range(1, mx + 1):
        s = g.gsl_splinalg_itersolve_iterate(c, vec(b), tol, x, w); h.append((k, g.gsl_splinalg_itersolve_normr(w)))
        if s == 0: break
    return {'x': lst(x), 'converged': 'yes' if s == 0 else 'no', 'iterations': tab('iteration residual', h)}
@F('gsl_spblas_dgemv', 'D1B4', 'Product y = alpha A x + beta y with a sparse matrix given by its nonzero elements: row, column, value', 'rows:u=3; columns:u=3; A:M=1 1 4/1 2 1/2 2 3/3 1 2; x:V=1 2 3; y:V=0 0 0; alpha:d=1; beta:d=0; operation:(A|transposed A)=A')
def _(n, m, A, x, y, al, be, k): v = vec(y); ok(g.gsl_spblas_dgemv(111 if k == 'A' else 112, al, g.gsl_spmatrix_compress(sp(A, n, m), 1), vec(x), be, v)); return {'y': lst(v)}
@F('gsl_spblas_dgemm', 'D1B6', 'Product and sum of two square sparse matrices given by their nonzero elements: row, column, value', 'n:u=3; A:M=1 1 4/1 2 1/2 2 3/3 1 2; B:M=1 1 1/2 3 5/3 3 2; alpha:d=1', 'gsl_spmatrix_add, gsl_spmatrix_compress, gsl_spmatrix_norm1')
def _(n, A, B, al):
    limit(n, 200, 'n'); a, b = (g.gsl_spmatrix_compress(sp(q, n, n), 1) for q in (A, B)); c, d = (g.gsl_spmatrix_alloc_nzmax(n, n, 1, 1) for _ in range(2)); ok(g.gsl_spblas_dgemm(al, a, b, c)); ok(g.gsl_spmatrix_add(d, a, b)); return {'alpha A B': trip(c), 'A + B': trip(d), 'norm 1 of A': g.gsl_spmatrix_norm1(a)}
@F('gsl_spmatrix_compress', 'D1B9', 'Compressed column or row storage of a sparse matrix given by its nonzero elements: row, column, value', 'rows:u=4; columns:u=4; A:M=1 1 4/1 3 1/2 2 3/4 1 2/4 4 7; format:(compressed column|compressed row)=compressed column', 'gsl_spmatrix_nnz, gsl_spmatrix_sp2d')
def _(n, m, A, k):
    limit(n*m, 40000, 'The size'); a = g.gsl_spmatrix_compress(sp(A, n, m), 1 if 'col' in k else 2); z = a.nz; q = m if 'col' in k else n; d = zmat(n, m); g.gsl_spmatrix_sp2d(d, a); return {'nonzero elements': g.gsl_spmatrix_nnz(a), 'indices i (from 0)': a.i[0][a.i[1]:a.i[1]+z], 'pointers p (from 0)': a.p[0][a.p[1]:a.p[1]+q+1], 'values': a.data[0][a.data[1]:a.data[1]+z], 'full matrix': rows(d)}
# ================================================================ transforms
@F('gsl_fft_complex_transform', 'J1A2', 'Discrete Fourier transform of complex data of any length (mixed radix)', 'x:VC=1 2 3 4 3 2; direction:(forward|backward|inverse)=forward', 'gsl_fft_complex_forward, gsl_fft_complex_backward, gsl_fft_complex_inverse')
def _(x, k): n = len(x); d = ([q for z in x for q in (z.real, z.imag)], 0); ok(getattr(g, 'gsl_fft_complex_' + k)(d, 1, n, g.gsl_fft_complex_wavetable_alloc(n), g.gsl_fft_complex_workspace_alloc(n))); return {'transform': [complex(*d[0][2*i:2*i+2]) for i in range(n)]}
@F('gsl_fft_complex_radix2_transform', 'J1A2', 'Discrete Fourier transform of complex data whose length is a power of 2, decimation in time or in frequency', 'x:VC=1 2 3 4 0 0 0 0; direction:(forward|backward|inverse)=forward; decimation:(time|frequency)=time', 'gsl_fft_complex_radix2_dif_transform')
def _(x, k, q): n = len(x); d = ([r for z in x for r in (z.real, z.imag)], 0); ok(getattr(g, 'gsl_fft_complex_radix2_' + ('dif_' if q[0] == 'f' else '') + k)(d, 1, n)); return {'transform': [complex(*d[0][2*i:2*i+2]) for i in range(n)]}
@F('gsl_fft_real_transform', 'J1A1', 'Fourier transform of real data of any length, with amplitude and phase of each harmonic', 'x:V=1 2 3 4 3 2 1 0', 'gsl_fft_halfcomplex_unpack, gsl_fft_real_wavetable_alloc')
def _(x):
    n = len(x); d = arr(x); ok(g.gsl_fft_real_transform(d, 1, n, g.gsl_fft_real_wavetable_alloc(n), g.gsl_fft_real_workspace_alloc(n))); c = zeros(2*n); g.gsl_fft_halfcomplex_unpack(d, c, 1, n); z = [complex(*c[0][2*i:2*i+2]) for i in range(n)]; return {'half-complex coefficients': d[0], 'transform': z, 'spectrum': tab('harmonic amplitude phase', [(i, abs(z[i]), math.atan2(z[i].imag, z[i].real)) for i in range(n//2 + 1)])}
@F('gsl_fft_halfcomplex_inverse', 'J1A1', 'Inverse Fourier transform from half-complex coefficients to real data', 'c:V=16 -6.82842712 0 -1.17157288 0 0 0 0', 'gsl_fft_halfcomplex_wavetable_alloc')
def _(x): n = len(x); d = arr(x); ok(g.gsl_fft_halfcomplex_inverse(d, 1, n, g.gsl_fft_halfcomplex_wavetable_alloc(n), g.gsl_fft_real_workspace_alloc(n))); return {'data': d[0]}
@F('gsl_wavelet_transform', 'J3', 'Discrete wavelet transform of data whose length is a power of 2; small coefficients may be set to zero before the inverse', 'x:V=1 2 3 5 8 13 21 34; family:(daubechies|daubechies_centered|haar|haar_centered|bspline|bspline_centered)=daubechies; member:u=4; coefficients kept:u=4', 'gsl_wavelet_alloc, gsl_wavelet_transform_forward, gsl_wavelet_transform_inverse')
def _(x, k, m, keep):
    n = len(x); w = g.gsl_wavelet_alloc(getattr(g, 'gsl_wavelet_' + k), m)
    if w is None: raise ValueError('This member does not exist: Daubechies 4, 6, ..., 20; Haar 2; B-spline 103, 105, 202, 204, 206, 208, 301, 303, 305, 307, 309')
    s = g.gsl_wavelet_workspace_alloc(n); d = arr(x); ok(g.gsl_wavelet_transform_forward(w, d, 1, n, s)); c = list(d[0]); big = sorted(range(n), key=lambda i: -abs(c[i]))[:keep]; e = ([q if i in big else 0.0 for i, q in enumerate(c)], 0); ok(g.gsl_wavelet_transform_inverse(w, e, 1, n, s)); return {'coefficients': c, 'data rebuilt from the kept coefficients': e[0]}
@F('gsl_wavelet2d_transform_matrix', 'J3', 'Two-dimensional wavelet transform of a square matrix whose size is a power of 2', 'A:M=1 2 3 4/2 3 4 5/3 4 5 6/4 5 6 9; family:(daubechies|haar|bspline)=haar; member:u=2; form:(standard|nonstandard)=standard; direction:(forward|inverse)=forward', 'gsl_wavelet2d_nstransform_matrix')
def _(A, k, m, f, d):
    w = g.gsl_wavelet_alloc(getattr(g, 'gsl_wavelet_' + k), m)
    if w is None: raise ValueError('This member of the family does not exist')
    a = mat(A); ok(getattr(g, 'gsl_wavelet2d_%stransform_matrix_%s' % ('ns' if f[0] == 'n' else '', d))(w, a, g.gsl_wavelet_workspace_alloc(len(A)))); return {'transform': rows(a)}
@F('gsl_dht_apply', 'J4', 'Discrete Hankel transform of a function f(r) on 0 < r < xmax with the Bessel function J_nu', 'f(r):f=exp(-r^2); nu:d=0; xmax:d=5; points:u=32', 'gsl_dht_new, gsl_dht_x_sample, gsl_dht_k_sample')
def _(f, nu, x, n): limit(n, 256); t = g.gsl_dht_new(n, nu, x); r = [g.gsl_dht_x_sample(t, i) for i in range(n)]; o = zeros(n); ok(g.gsl_dht_apply(t, arr([f(q) for q in r]), o)); return {'transform': tab('k F(k)', [(g.gsl_dht_k_sample(t, i), o[0][i]) for i in range(n)]), 'samples': tab('r f(r)', [(q, f(q)) for q in r])}
@F('gsl_sum_levin_u_accel', 'A7', 'Sum of a slowly convergent series by the Levin u-transform; the terms are a function of k = 0, 1, 2, ...', 'term(k):f=1/(k+1)^2; terms:u=20', 'gsl_sum_levin_u_alloc, gsl_sum_levin_utrunc_accel')
def _(f, n): limit(n, 200, 'The number of terms'); t = [f(float(k)) for k in range(n)]; w = g.gsl_sum_levin_u_alloc(n); s, e = D1(2); ok(g.gsl_sum_levin_u_accel(arr(t), n, w, s, e)); return {'accelerated sum': val(s), 'error estimate': val(e), 'plain sum of the terms used': w.sum_plain, 'terms used': w.terms_used}
@F('gsl_cheb_init', 'K1A', 'Chebyshev approximation of a function on an interval, with its derivative and integral series', 'f(x):f=exp(sin(x)); a:d=0; b:d=3; order:u=12; x0:d=1', 'gsl_cheb_eval_err, gsl_cheb_calc_deriv, gsl_cheb_calc_integ')
def _(f, a, b, n, x):
    limit(n, 400, 'The order'); c, d, i = (g.gsl_cheb_alloc(n) for _ in range(3)); ok(g.gsl_cheb_init(c, func(f), a, b)); g.gsl_cheb_calc_deriv(d, c); g.gsl_cheb_calc_integ(i, c); r, e = D1(2); g.gsl_cheb_eval_err(c, x, r, e); return {'approximation at x0': val(r), 'error estimate': val(e), 'exact value at x0': f(x), 'derivative at x0': g.gsl_cheb_eval(d, x), 'integral from a to x0': g.gsl_cheb_eval(i, x), 'coefficients (the first is halved when summed)': c.c[0][c.c[1]:c.c[1]+n+1]}
# ================================================================ integration
QF = 'f(x):f=%s; a:d=%s; b:d=%s; epsabs:d=%s; epsrel:d=%s'
def _undef(f):
    def h(x):
        try: return f(x)
        except ValueError: return math.nan
    return h
def _w(n): return g.gsl_integration_workspace_alloc(limit(n, 5000, 'The limit'))
def _q(r, e, s, w=None, **k): o = {'integral': val(r), 'error estimate': val(e)}; o.update(k); o.update({'intervals': w.size} if w else {}); s and o.update(warning=message(s)); return o
@F('gsl_integration_qng', 'H2A1A2', 'Integral of a smooth function by the nonadaptive Gauss-Kronrod rules', QF % ('exp(-x)*cos(x)', 0, 3, 0, '1e-9'))
def _(f, a, b, ea, er): r, e = D1(2); n = ([0], 0); s = g.gsl_integration_qng(func(f), a, b, ea, er, r, e, n); return _q(r, e, s, evaluations=n[0][0])
@F('gsl_integration_qag', 'H2A1A1', 'Integral by adaptive integration with a chosen Gauss-Kronrod rule', QF % ('1/(1+x^2)', 0, 1, 0, '1e-10') + '; rule:(15 points|21 points|31 points|41 points|51 points|61 points)=21 points; limit:u=200', 'gsl_integration_workspace_alloc')
def _(f, a, b, ea, er, k, n): r, e = D1(2); w = _w(n); s = g.gsl_integration_qag(func(f), a, b, ea, er, n, int(k[0]), w, r, e); return _q(r, e, s, w)
@F('gsl_integration_qags', 'H2A1A1', 'Integral of a function with end-point singularities by adaptive integration and extrapolation', QF % ('log(x)/sqrt(x)', 0, 1, 0, '1e-7') + '; limit:u=1000', 'gsl_integration_workspace_alloc')
def _(f, a, b, ea, er, n): r, e = D1(2); w = _w(n); s = g.gsl_integration_qags(func(f), a, b, ea, er, n, w, r, e); return _q(r, e, s, w)
@F('gsl_integration_qagp', 'H2A2A1', 'Integral with known singular points inside the interval; the list holds both limits and the points between them', 'f(x):f=x^3*log(abs((x^2-1)*(x^2-2))); points:V=0 1 1.4142135623730951 3; epsabs:d=0; epsrel:d=1e-6; limit:u=1000')
def _(f, p, ea, er, n): r, e = D1(2); w = _w(n); s = g.gsl_integration_qagp(func(f), arr(p), len(p), ea, er, n, w, r, e); return _q(r, e, s, w)
@F('gsl_integration_qagi', 'H2A4A1', 'Integral over an infinite or half-infinite range', 'f(x):f=exp(-x^2)/(1+x^2); range:(minus infinity to infinity|a to infinity|minus infinity to a)=minus infinity to infinity; a:d=0; epsabs:d=0; epsrel:d=1e-9; limit:u=1000', 'gsl_integration_qagiu, gsl_integration_qagil')
def _(f, k, a, ea, er, n): r, e = D1(2); w = _w(n); F_ = func(f); s = g.gsl_integration_qagi(F_, ea, er, n, w, r, e) if k.endswith('to infinity') and k[0] == 'm' else g.gsl_integration_qagiu(F_, a, ea, er, n, w, r, e) if k[0] == 'a' else g.gsl_integration_qagil(F_, a, ea, er, n, w, r, e); return _q(r, e, s, w)
@F('gsl_integration_qawc', 'H2A2A1', 'Cauchy principal value of the integral of f(x)/(x - c)', 'f(x):f=1/(5*x^3+6); a:d=-1; b:d=5; c:d=0; epsabs:d=0; epsrel:d=1e-8; limit:u=1000')
def _(f, a, b, c, ea, er, n): r, e = D1(2); w = _w(n); s = g.gsl_integration_qawc(func(f), a, b, c, ea, er, n, w, r, e); return _q(r, e, s, w)
@F('gsl_integration_qaws', 'H2A2A1', 'Integral with algebraic-logarithmic end-point singularities: weight (x-a)^alpha (b-x)^beta log(x-a)^mu log(b-x)^nu', 'f(x):f=0 if x == 0 else 1/(1+log(x)^2); a:d=0; b:d=1; alpha:d=0; beta:d=0; mu:u=1; nu:u=0; epsabs:d=0; epsrel:d=1e-7; limit:u=1000', 'gsl_integration_qaws_table_alloc')
def _(f, a, b, al, be, mu, nu, ea, er, n):
    t = g.gsl_integration_qaws_table_alloc(al, be, mu, nu)
    if t is None: raise ValueError('alpha and beta must be greater than -1; mu and nu are 0 or 1')
    r, e = D1(2); w = _w(n); s = g.gsl_integration_qaws(func(f), a, b, t, ea, er, n, w, r, e); return _q(r, e, s, w)
@F('gsl_integration_qawo', 'H2A2A1', 'Integral of f(x) sin(omega x) or f(x) cos(omega x)', 'f(x):f=0 if x == 0 else log(x); weight:(sine|cosine)=sine; omega:d=31.41592653589793; a:d=0; b:d=1; epsabs:d=0; epsrel:d=1e-7; limit:u=1000', 'gsl_integration_qawo_table_alloc')
def _(f, k, om, a, b, ea, er, n): r, e = D1(2); w = _w(n); t = g.gsl_integration_qawo_table_alloc(om, b - a, int(k == 'sine'), 20); s = g.gsl_integration_qawo(func(f), a, ea, er, n, w, t, r, e); return _q(r, e, s, w)
@F('gsl_integration_qawf', 'H2A3A1', 'Fourier integral of f(x) sin(omega x) or f(x) cos(omega x) from a to infinity', 'f(x):f=1/sqrt(x); weight:(sine|cosine)=cosine; omega:d=1.5707963267948966; a:d=1e-9; epsabs:d=1e-7; limit:u=1000')
def _(f, k, om, a, ea, n): r, e = D1(2); w, c = _w(n), _w(n); t = g.gsl_integration_qawo_table_alloc(om, 1.0, int(k == 'sine'), 20); s = g.gsl_integration_qawf(func(f), a, ea, n, w, c, t, r, e); return _q(r, e, s)
@F('gsl_integration_cquad', 'H2A1A1', 'Integral by doubly adaptive Clenshaw-Curtis quadrature; accepts singular and undefined values', QF % ('1/sqrt(x)', 0, 1, 0, '1e-10'), 'gsl_integration_cquad_workspace_alloc')
def _(f, a, b, ea, er): r, e = D1(2); n = ([0], 0); s = g.gsl_integration_cquad(func(_undef(f)), a, b, ea, er, g.gsl_integration_cquad_workspace_alloc(200), r, e, n); return _q(r, e, s, evaluations=n[0][0])
@F('gsl_integration_romberg', 'H2A1A1', 'Integral of a smooth function by Romberg extrapolation of the trapezoidal rule', QF % ('exp(-x)*sin(x)', 0, 2, 0, '1e-10'), 'gsl_integration_romberg_alloc')
def _(f, a, b, ea, er): r = D1()[0]; n = ([0], 0); s = g.gsl_integration_romberg(func(f), a, b, ea, er, r, n, g.gsl_integration_romberg_alloc(20)); o = {'integral': val(r), 'evaluations': n[0][0]}; s and o.update(warning=message(s)); return o
@F('gsl_integration_glfixed', 'H2A1A2', 'Integral by a Gauss-Legendre rule with a fixed number of points, with nodes and weights', 'f(x):f=exp(-x^2); a:d=0; b:d=1; points:u=8', 'gsl_integration_glfixed_table_alloc, gsl_integration_glfixed_point')
def _(f, a, b, n):
    t = g.gsl_integration_glfixed_table_alloc(limit(n, 1024)); p = []
    for i in range(n): x, w = D1(2); g.gsl_integration_glfixed_point(a, b, i, x, w, t); p.append((val(x), val(w)))
    return {'integral': g.gsl_integration_glfixed(func(f), a, b, t), 'rule': tab('node weight', p)}
@F('gsl_integration_fixed', 'H2C', 'Gaussian quadrature with a classical weight function, with nodes and weights', 'f(x):f=x^2+1; weight:(legendre|chebyshev|gegenbauer|jacobi|laguerre|hermite|exponential|rational|chebyshev2)=hermite; points:u=6; a:d=0; b:d=1; alpha:d=0; beta:d=0', 'gsl_integration_fixed_alloc, gsl_integration_fixed_nodes, gsl_integration_fixed_weights')
def _(f, k, n, a, b, al, be):
    w = g.gsl_integration_fixed_alloc(getattr(g, 'gsl_integration_fixed_' + k), limit(n, 300), a, b, al, be)
    if w is None: raise ValueError('The parameters are not valid for this weight function')
    r = D1()[0]; g.gsl_integration_fixed(func(f), r, w); x, v = g.gsl_integration_fixed_nodes(w), g.gsl_integration_fixed_weights(w); return {'integral': val(r), 'rule': tab('node weight', [(x[0][x[1]+i], v[0][v[1]+i]) for i in range(n)])}
@F('gsl_monte_integrate', 'H2B2', 'Integral of a function of several variables over a box by Monte Carlo integration', 'f(n,x[]):f=1/(1 - cos(x[1])*cos(x[2])*cos(x[3]))/pi^3; lower:V=0 0 0; upper:V=3.141592653589793 3.141592653589793 3.141592653589793; calls:u=20000; method:(vegas|miser|plain)=vegas; generator:' + RNG, 'gsl_monte_vegas_integrate, gsl_monte_miser_integrate, gsl_monte_plain_integrate')
def _(f, lo, up, n, k, gen, seed):
    d = same(lo, up); limit(n, 500000, 'The number of calls'); F_ = g.struct('gsl_monte_function_struct', lambda x, m, p: _nan0(f, d, [x[0][x[1]+i] for i in range(d)]), d, None); s = getattr(g, 'gsl_monte_%s_alloc' % k)(d); r, e = D1(2); q = rng(gen, seed); o = {}
    run = lambda c: ok(getattr(g, 'gsl_monte_%s_integrate' % k)(F_, arr(lo), arr(up), d, c, q, s, r, e))
    if k == 'vegas':
        run(max(n//10, 100))
        for i in range(1, 9):                       # repeated until the partial results agree, as the reference manual recommends
            run(max(n//5, 100)); c = g.gsl_monte_vegas_chisq(s)
            if abs(c - 1) <= 0.5: break
        o['chi-square per degree of freedom'] = c; o['repetitions'] = i
    else: run(n)
    return {'integral': val(r), 'standard error': val(e), **o}
def _nan0(f, *a):
    try: v = float(f(*a))
    except (ZeroDivisionError, OverflowError): return 0.0
    return v if math.isfinite(v) else 0.0
@F('gsl_integration_lebedev', 'H2B2', 'Integral of a function f(x, y, z) over the surface of the unit sphere by a Lebedev rule', 'f(x,y,z):f=x^2+y^4*z^2+1; points:u=50', 'gsl_integration_lebedev_alloc')
def _(f, n):
    w = g.gsl_integration_lebedev_alloc(n)
    if w is None: raise ValueError('There is no Lebedev rule with %d points; use for example 6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434, 590, 770 or 974' % n)
    P = [[q[0][q[1]+i] for i in range(n)] for q in (w.x, w.y, w.z, w.weights)]; return {'integral': math.fsum(d*f(a, b, c) for a, b, c, d in zip(*P)), 'rule': tab('x y z weight', zip(*P))}
# ================================================================ differentiation
def _dp(order, meth, kind): p = g.gsl_deriv_default_parameters(order, meth); p.stencil_type = ['central', 'forward', 'backward'].index(kind); return p
@F('gsl_deriv_adaptive', 'H1', 'Derivative of order 1 to 4 of a function at a point, with automatic step and error estimate', 'f(x):f=exp(sin(x)); x:d=1; order:u=1; accuracy order:u=4; differences:(central|forward|backward)=central', 'gsl_deriv_default_parameters')
def _(f, x, o, m, k): r, e, h = D1(3); n = ([0], 0); s = g.gsl_deriv_adaptive(_dp(o, m, k), func(f), x, r, e, h, n, None); ok(s); return {'derivative': val(r), 'error estimate': val(e), 'final step': val(h), 'evaluations': n[0][0]}
@F('gsl_deriv_central', 'H1', 'First derivative with an adaptive difference rule that starts from the step h', 'f(x):f=x^1.5; x:d=2; h:d=1e-8; differences:(central|forward|backward)=central', 'gsl_deriv_forward, gsl_deriv_backward')
def _(f, x, h, k): r, e = D1(2); ok(getattr(g, 'gsl_deriv_' + k)(func(f), x, h, r, e)); return {'derivative': val(r), 'error estimate': val(e)}
def _xs(x): b, o = x.data; return [b[o + i*x.stride] for i in range(x.size)]
@F('gsl_deriv_gradient', 'H1', 'Gradient of a function of several variables by numerical differentiation', 'f(n,x[]):f=sin(x[1])*exp(x[2])+x[1]*x[2]^2; x:V=1 0.5', 'gsl_deriv_gradient_fixed')
def _(f, x): n = len(x); r, e, h = (vec([0.0]*n) for _ in range(3)); c = ([0], 0); ok(g.gsl_deriv_gradient(g.gsl_deriv_default_parameters(1, 4), g.struct('gsl_deriv_function', lambda v, p: float(f(n, _xs(v))), n, None), vec(x), r, e, h, c, vec([0.0]*n))); return {'gradient': lst(r), 'error estimate': lst(e), 'evaluations': c[0][0]}
def _sys(f, n, m):
    def h(v, p, out):
        r = [0.0]*m; f(n, _xs(v), r)
        for i, y in enumerate(r): out.data[0][out.data[1] + i*out.stride] = y if y == y else math.nan
        return 0
    return h
@F('gsl_deriv_jacobian', 'H1', 'Jacobian matrix of a system of functions by numerical differentiation', 'F(n,x[],f[]):f=f[1] = x[1]^2*x[2]\\nf[2] = 5*x[1] + sin(x[2]); x:V=1 2; functions:u=2', 'gsl_deriv_jacobian_alloc')
def _(f, x, m): n = len(x); limit(m, 100, 'The number of functions'); J, E, H = (zmat(m, n) for _ in range(3)); c = ([0], 0); w = g.gsl_deriv_jacobian_alloc(g.gsl_deriv_default_parameters(1, 4), m, n); ok(g.gsl_deriv_jacobian(g.struct('gsl_deriv_vec_function', _sys(f, n, m), n, m, None), vec(x), J, E, H, c, w)); return {'Jacobian': rows(J), 'error estimate': rows(E)}
# ================================================================ nonlinear equations and minimization
@F('gsl_root_fsolver', 'F1B', 'Root of f(x) = 0 inside an interval where the function changes sign', 'f(x):f=x^2-5; lower:d=0; upper:d=5; method:(brent|aps|falsepos|bisection)=brent; epsabs:d=0; epsrel:d=1e-12; iterations:u=100', 'gsl_root_fsolver_alloc, gsl_root_fsolver_iterate, gsl_root_test_interval')
def _(f, a, b, k, ea, er, mx):
    s = g.gsl_root_fsolver_alloc(getattr(g, 'gsl_root_fsolver_' + k)); ok(g.gsl_root_fsolver_set(s, func(f), a, b)); h = []; st = -2
    for i in range(1, mx + 1):
        ok(g.gsl_root_fsolver_iterate(s)); r, lo, up = g.gsl_root_fsolver_root(s), g.gsl_root_fsolver_x_lower(s), g.gsl_root_fsolver_x_upper(s); h.append((i, lo, up, r)); st = g.gsl_root_test_interval(lo, up, ea, er)
        if st == 0: break
    return {'root': r, 'f(root)': f(r), 'converged': 'yes' if st == 0 else 'no', 'iterations': tab('iteration lower upper root', h)}
@F('gsl_root_fdfsolver', 'F1A', 'Root of f(x) = 0 from a starting value, with the derivative typed by the user', 'f(x):f=x^2-5; df(x):f=2*x; x0:d=5; method:(newton|secant|steffenson)=newton; epsabs:d=0; epsrel:d=1e-12; iterations:u=100', 'gsl_root_fdfsolver_alloc, gsl_root_fdfsolver_iterate, gsl_root_test_delta')
def _(f, d, x, k, ea, er, mx):
    def both(x, p, y, z): y[0][y[1]] = f(x); z[0][z[1]] = d(x)
    F_ = g.struct('gsl_function_fdf_struct', lambda x, p: f(x), lambda x, p: d(x), both, None); s = g.gsl_root_fdfsolver_alloc(getattr(g, 'gsl_root_fdfsolver_' + k)); ok(g.gsl_root_fdfsolver_set(s, F_, x)); h = []; st = -2
    for i in range(1, mx + 1):
        x0 = x; ok(g.gsl_root_fdfsolver_iterate(s)); x = g.gsl_root_fdfsolver_root(s); h.append((i, x, x - x0)); st = g.gsl_root_test_delta(x, x0, ea, er)
        if st == 0: break
    return {'root': x, 'f(root)': f(x), 'converged': 'yes' if st == 0 else 'no', 'iterations': tab('iteration root change', h)}
@F('gsl_min_fminimizer', 'G1A1', 'Minimum of a function of one variable inside an interval, from a point where it is lower than at both ends', 'f(x):f=cos(x)+1; lower:d=0; start:d=2; upper:d=6; method:(brent|goldensection|quad_golden)=brent; epsabs:d=1e-6; epsrel:d=0; iterations:u=100', 'gsl_min_fminimizer_alloc, gsl_min_fminimizer_iterate, gsl_min_test_interval')
def _(f, a, m, b, k, ea, er, mx):
    s = g.gsl_min_fminimizer_alloc(getattr(g, 'gsl_min_fminimizer_' + k)); ok(g.gsl_min_fminimizer_set(s, func(f), m, a, b)); h = []; st = -2
    for i in range(1, mx + 1):
        ok(g.gsl_min_fminimizer_iterate(s)); r, lo, up = g.gsl_min_fminimizer_x_minimum(s), g.gsl_min_fminimizer_x_lower(s), g.gsl_min_fminimizer_x_upper(s); h.append((i, lo, up, r)); st = g.gsl_min_test_interval(lo, up, ea, er)
        if st == 0: break
    return {'minimum at x': r, 'f(x)': g.gsl_min_fminimizer_f_minimum(s), 'converged': 'yes' if st == 0 else 'no', 'iterations': tab('iteration lower upper x', h)}
ROS = 'F(n,x[],f[]):f=f[1] = 1 - x[1]\\nf[2] = 10*(x[2] - x[1]^2)'
def _hist(n, more): return ['iteration'] + ['x%d' % (i + 1) for i in range(min(n, 8))] + more
@F('gsl_multiroot_fsolver', 'F2A', 'Solution of a system of nonlinear equations without derivatives', ROS + '; x:V=-10 -5; method:(hybrids|hybrid|dnewton|broyden)=hybrids; epsabs:d=1e-10; iterations:u=200', 'gsl_multiroot_fsolver_alloc, gsl_multiroot_fsolver_iterate, gsl_multiroot_test_residual')
def _(f, x, k, ea, mx):
    n = len(x); F_ = g.struct('gsl_multiroot_function_struct', _sys(f, n, n), n, None); s = g.gsl_multiroot_fsolver_alloc(getattr(g, 'gsl_multiroot_fsolver_' + k), n); ok(g.gsl_multiroot_fsolver_set(s, F_, vec(x))); return _mr(s, 'fsolver', n, ea, mx)
def _mr(s, k, n, ea, mx):
    h = []; st = -2; w = None
    for i in range(1, mx + 1):
        q = getattr(g, 'gsl_multiroot_%s_iterate' % k)(s); X, R = lst(s.x), lst(s.f); h.append([i] + X[:8] + [math.sqrt(sum(r*r for r in R))])
        if q: w = message(q); break
        st = g.gsl_multiroot_test_residual(s.f, ea)
        if st == 0: break
    o = {'x': X, 'f(x)': R, 'converged': 'yes' if st == 0 else 'no'}; w and o.update(warning=w); o['iterations'] = Table(_hist(n, ['|f|']), h); return o
def _jac(j, n, p):
    def h(v, q, J):
        a = [0.0]*(n*p); j(n, _xs(v), a); b, o = J.data
        for i in range(n):
            for k in range(p): b[o + i*J.tda + k] = a[i + k*n]
        return 0
    return h
@F('gsl_multiroot_fdfsolver', 'F2A', 'Solution of a system of nonlinear equations with the Jacobian matrix typed by the user', ROS + '; J(n,x[],J[n]):f=J[1,1] = -1\\nJ[1,2] = 0\\nJ[2,1] = -20*x[1]\\nJ[2,2] = 10; x:V=-10 -5; method:(hybridsj|hybridj|newton|gnewton)=gnewton; epsabs:d=1e-10; iterations:u=200', 'gsl_multiroot_fdfsolver_alloc, gsl_multiroot_fdfsolver_iterate')
def _(f, j, x, k, ea, mx):
    n = len(x); a, b = _sys(f, n, n), _jac(j, n, n); F_ = g.struct('gsl_multiroot_function_fdf_struct', a, b, lambda v, p, y, J: a(v, p, y) or b(v, p, J), n, None); s = g.gsl_multiroot_fdfsolver_alloc(getattr(g, 'gsl_multiroot_fdfsolver_' + k), n); ok(g.gsl_multiroot_fdfsolver_set(s, F_, vec(x))); return _mr(s, 'fdfsolver', n, ea, mx)
@F('gsl_multimin_fminimizer', 'G1B1', 'Minimum of a function of several variables by the Nelder-Mead simplex, without derivatives', 'f(n,x[]):f=10*(x[1]-1)^2+20*(x[2]-2)^2+30; x:V=5 7; step:V=1 1; method:(nmsimplex2|nmsimplex|nmsimplex2rand)=nmsimplex2; size:d=1e-8; iterations:u=500', 'gsl_multimin_fminimizer_alloc, gsl_multimin_fminimizer_iterate, gsl_multimin_test_size')
def _(f, x, step, k, tol, mx):
    n = same(x, step); F_ = g.struct('gsl_multimin_function_struct', lambda v, p: float(f(n, _xs(v))), n, None); s = g.gsl_multimin_fminimizer_alloc(getattr(g, 'gsl_multimin_fminimizer_' + k), n); ok(g.gsl_multimin_fminimizer_set(s, F_, vec(x), vec(step))); h = []; st = -2
    for i in range(1, mx + 1):
        if g.gsl_multimin_fminimizer_iterate(s): break
        z = g.gsl_multimin_fminimizer_size(s); h.append([i] + lst(s.x)[:8] + [s.fval, z]); st = g.gsl_multimin_test_size(z, tol)
        if st == 0: break
    return {'x': lst(s.x), 'minimum': s.fval, 'converged': 'yes' if st == 0 else 'no', 'iterations': Table(_hist(n, ['f', 'size']), h)}
@F('gsl_multimin_fdfminimizer', 'G1B2', 'Minimum of a function of several variables with the gradient typed by the user', 'f(n,x[]):f=10*(x[1]-1)^2+20*(x[2]-2)^2+30; G(n,x[],g[]):f=g[1] = 20*(x[1]-1)\\ng[2] = 40*(x[2]-2); x:V=5 7; method:(vector_bfgs2|vector_bfgs|conjugate_fr|conjugate_pr|steepest_descent)=vector_bfgs2; step:d=0.01; line tolerance:d=0.1; gradient tolerance:d=1e-6; iterations:u=200', 'gsl_multimin_fdfminimizer_alloc, gsl_multimin_fdfminimizer_iterate, gsl_multimin_test_gradient')
def _(f, d, x, k, step, tol, eg, mx):
    n = len(x); a = lambda v, p: float(f(n, _xs(v))); q = _sys(d, n, n); b = lambda v, p, G: q(v, p, G) and None
    def c(v, p, y, G): y[0][y[1]] = a(v, p); b(v, p, G)
    s = g.gsl_multimin_fdfminimizer_alloc(getattr(g, 'gsl_multimin_fdfminimizer_' + k), n); ok(g.gsl_multimin_fdfminimizer_set(s, g.struct('gsl_multimin_function_fdf_struct', a, b, c, n, None), vec(x), step, tol)); h = []; st = -2
    for i in range(1, mx + 1):
        if g.gsl_multimin_fdfminimizer_iterate(s): break
        h.append([i] + lst(s.x)[:8] + [s.f]); st = g.gsl_multimin_test_gradient(s.gradient, eg)
        if st == 0: break
    return {'x': lst(s.x), 'minimum': s.f, 'gradient': lst(s.gradient), 'converged': 'yes' if st == 0 else 'no', 'iterations': Table(_hist(n, ['f']), h)}
@F('gsl_siman_solve', 'G1B1', 'Global minimum of a function of several variables by simulated annealing', 'f(n,x[]):f=exp(-(x[1]-1)^2)*sin(8*x[1]); x:V=15.5; step:d=1; tries:u=20; iterations at each T:u=20; Boltzmann k:d=1; initial T:d=0.5; cooling factor:d=1.05; final T:d=0.002; generator:' + RNG)
def _(f, x, step, tr, it, k, t0, mu, t1, gen, seed):
    n = len(x); mu = float(mu)
    if mu <= 1 or not 0 < t1 < t0: raise ValueError('The cooling factor must be greater than 1 and 0 < final T < initial T')
    if (tr + 1)*it*math.log(t0/t1)/math.log(mu) > 3e5: raise ValueError('These settings need too many evaluations; use a larger cooling factor')
    q = rng(gen, seed); X = [float(a) for a in x]; best = [math.inf, X[:]]
    def E(p):
        v = _big(f, n, p)
        if v < best[0]: best[0] = v; best[1] = p[:]
        return v
    def S(r, p, h):
        for i in range(n): p[i] += g.gsl_rng_uniform(r)*2*h - h
    def C(s, d): d[:] = s
    g.gsl_siman_solve(q, X, E, S, lambda a, b: math.dist(a, b), None, C, lambda p: p[:], lambda p: None, 0, g.struct('gsl_siman_params_t', tr, it, step, k, t0, mu, t1)); return {'x': best[1], 'minimum': best[0]}
def _big(f, *a):
    try: v = float(f(*a))
    except (ZeroDivisionError, OverflowError): return math.inf
    return v if v == v else math.inf
# ================================================================ differential equations
@F('gsl_odeiv2_driver', 'I1A1A', 'Solution of a system of ordinary differential equations y\' = f(t, y) with step-size control', 'F(n,t,y[],dy[]):f=dy[1] = y[2]\\ndy[2] = -y[1] - 10*y[2]*(y[1]^2 - 1); t0:d=0; t1:d=20; y0:V=1 0; points:u=100; method:(rk8pd|rkf45|rkck|rk4|rk2|msadams)=rk8pd; epsabs:d=1e-8; epsrel:d=1e-8; first step:d=1e-6', 'gsl_odeiv2_driver_alloc_y_new, gsl_odeiv2_driver_apply')
def _(f, t0, t1, y, n, k, ea, er, h): return _ode(f, None, t0, t1, y, n, k, ea, er, h)
def _ode(f, j, t0, t1, y, n, k, ea, er, h):
    m = len(y); limit(n, 2000); cnt = [0]
    def F_(t, Y, dy, p):
        r = [0.0]*m; f(m, t, [Y[0][Y[1]+i] for i in range(m)], r); dy[0][dy[1]:dy[1]+m] = r; cnt[0] += 1
        if cnt[0] > 400000: raise Problem('Too many evaluations: the problem may be stiff; use the form for stiff systems or a larger tolerance')
        return 0 if all(math.isfinite(q) for q in r) else 9
    def J_(t, Y, df, dt, p):
        a = [0.0]*(m*m); z = [0.0]*m; j(m, t, [Y[0][Y[1]+i] for i in range(m)], a, z)
        for i in range(m): df[0][df[1]+i*m:df[1]+i*m+m] = [a[i + q*m] for q in range(m)]
        dt[0][dt[1]:dt[1]+m] = z; return 0
    s = g.struct('gsl_odeiv2_system', F_, J_ if j else None, m, None); d = g.gsl_odeiv2_driver_alloc_y_new(s, getattr(g, 'gsl_odeiv2_step_' + k), math.copysign(abs(h), t1 - t0), ea, er)
    if d is None: raise Problem(message(4))
    t = ([t0], 0); Y = arr(y); tb = [[t0] + list(y)]; st = 0
    for i in range(1, n + 1):
        st = g.gsl_odeiv2_driver_apply(d, t, t0 + i*(t1 - t0)/n, Y)
        if st: break
        tb.append([val(t)] + Y[0][:m])
    o = {'y at the last point': Y[0][:m], 'steps': d.e.count, 'rejected steps': d.e.failed_steps, 'evaluations': cnt[0]}; st and o.update(warning=message(st)); o['solution'] = Table(['t'] + ['y%d' % (i + 1) for i in range(m)], tb); return o
@F('gsl_odeiv2_driver_implicit', 'I1A2', 'Solution of a stiff system of ordinary differential equations by implicit methods, with the Jacobian typed by the user', 'F(n,t,y[],dy[]):f=dy[1] = y[2]\\ndy[2] = -y[1] - 100*y[2]*(y[1]^2 - 1); J(n,t,y[],J[n],dt[]):f=J[1,1] = 0\\nJ[1,2] = 1\\nJ[2,1] = -200*y[1]*y[2] - 1\\nJ[2,2] = -100*(y[1]^2 - 1)\\ndt[1] = 0\\ndt[2] = 0; t0:d=0; t1:d=100; y0:V=2 0; points:u=100; method:(bsimp|msbdf|rk4imp|rk2imp|rk1imp)=msbdf; epsabs:d=1e-6; epsrel:d=1e-6; first step:d=1e-6', 'gsl_odeiv2_driver_alloc_y_new, gsl_odeiv2_driver_apply')
def _(f, j, t0, t1, y, n, k, ea, er, h): return _ode(f, j, t0, t1, y, n, k, ea, er, h)
# ================================================================ interpolation
@F('gsl_spline_eval', 'E1A', 'Interpolation of tabulated data, with first and second derivatives and integral. The values of x must increase', 'x:V=0 1 2 3 4 5 6; y:V=0 0.84 0.91 0.14 -0.76 -0.96 -0.28; method:(cspline|cspline_periodic|akima|akima_periodic|steffen|linear|polynomial)=cspline; points:u=60', 'gsl_spline_init, gsl_spline_eval_deriv, gsl_spline_eval_deriv2, gsl_spline_eval_integ')
def _(x, y, k, n):
    m = same(x, y); limit(n, 5000); T = getattr(g, 'gsl_interp_' + k); lo = g.gsl_interp_type_min_size(T)
    if m < lo: raise ValueError('This method needs at least %d points' % lo)
    s = g.gsl_spline_alloc(T, m); ok(g.gsl_spline_init(s, arr(x), arr(y), m)); a = g.gsl_interp_accel_alloc(); r = []
    for i in range(n + 1): t = min(x[0] + (x[-1] - x[0])*i/n, x[-1]); r.append((t, g.gsl_spline_eval(s, t, a), g.gsl_spline_eval_deriv(s, t, a), g.gsl_spline_eval_deriv2(s, t, a)))
    return {'integral over the table': g.gsl_spline_eval_integ(s, x[0], x[-1], a), 'interpolation': tab("x y y' y''", r)}
@F('gsl_spline2d_eval', 'E2A', 'Interpolation on a rectangular grid; row i and column j of z hold the value at x[i], y[j]', 'x:V=0 1 2 3; y:V=0 1 2 3; z:M=0 1 4 9/1 2 5 10/4 5 8 13/9 10 13 18; method:(bicubic|bilinear)=bicubic; x0:d=1.5; y0:d=0.5', 'gsl_spline2d_init, gsl_spline2d_set, gsl_spline2d_eval_deriv_x, gsl_spline2d_eval_deriv_y')
def _(x, y, z, k, a, b):
    n, m = len(x), len(y)
    if len(z) != n or len(z[0]) != m: raise ValueError('z needs %d rows and %d columns' % (n, m))
    s = g.gsl_spline2d_alloc(getattr(g, 'gsl_interp2d_' + k), n, m)
    if s is None: raise ValueError(message(4))
    Z = zeros(n*m)
    for i in range(n):
        for j in range(m): g.gsl_spline2d_set(s, Z, i, j, float(z[i][j]))
    ok(g.gsl_spline2d_init(s, arr(x), arr(y), Z, n, m)); u, v = g.gsl_interp_accel_alloc(), g.gsl_interp_accel_alloc()
    if not (x[0] <= a <= x[-1] and y[0] <= b <= y[-1]): raise ValueError('The point is outside the grid')
    e = lambda q: getattr(g, 'gsl_spline2d_eval' + q)(s, a, b, u, v); return {'value': e(''), 'dz/dx': e('_deriv_x'), 'dz/dy': e('_deriv_y'), 'd2z/dx2': e('_deriv_xx'), 'd2z/dxdy': e('_deriv_xy'), 'd2z/dy2': e('_deriv_yy')}
@F('gsl_bspline_wlssolve', 'K1A1A1', 'Least-squares fit of a B-spline with uniform break points to weighted data', 'x:V=0 1 2 3 4 5 6 7 8 9 10; y:V=0 0.8 0.9 0.2 -0.7 -1 -0.3 0.7 1 0.4 -0.5; w:V=1 1 1 1 1 1 1 1 1 1 1; order:u=4; coefficients:u=7; points:u=50', 'gsl_bspline_alloc_ncontrol, gsl_bspline_init_uniform, gsl_bspline_calc, gsl_bspline_calc_deriv')
def _(x, y, w, k, nc, n):
    m = same(x, y, w); limit(n, 2000)
    if not 1 <= k <= nc <= m: raise ValueError('The numbers must satisfy order <= coefficients <= data points')
    s = g.gsl_bspline_alloc_ncontrol(k, nc); lo, up = min(x), max(x); ok(g.gsl_bspline_init_uniform(lo, up, s)); c = vec([0.0]*nc); q = D1()[0]; ok(g.gsl_bspline_wlssolve(vec(x), vec(y), vec(w), c, q, s)); r = []
    for i in range(n + 1): t = min(lo + (up - lo)*i/n, up); a, b = D1(2); g.gsl_bspline_calc(t, c, a, s); g.gsl_bspline_calc_deriv(t, c, 1, b, s); r.append((t, val(a), val(b)))
    return {'chi-square': val(q), 'coefficients': lst(c), 'fit': tab("x y y'", r)}
@F('gsl_bspline_eval_basis', 'E3', 'Values of the B-spline basis functions, their derivatives and integrals for given break points', 'order:u=4; breaks:V=0 1 2 3 5; x:d=2.5; derivatives:u=2', 'gsl_bspline_init_augment, gsl_bspline_eval_deriv_basis, gsl_bspline_basis_integ, gsl_bspline_greville_abscissa')
def _(k, b, x, nd):
    s = g.gsl_bspline_alloc(k, len(b)); ok(g.gsl_bspline_init_augment(vec(b), s)); n = g.gsl_bspline_ncontrol(s); B = zmat(n, nd + 1); ok(g.gsl_bspline_eval_deriv_basis(x, nd, B, s)); q = vec([0.0]*n); g.gsl_bspline_basis_integ(b[0], b[-1], q, s); return {'basis functions (rows) and derivatives of order 0, 1, ... (columns)': rows(B), 'integrals': lst(q), 'Greville abscissae': [g.gsl_bspline_greville_abscissa(i, s) for i in range(n)]}
# ================================================================ least squares
@F('gsl_fit_linear', 'L8A1', 'Straight line y = c0 + c1 x through data by least squares, with weights if they are given', 'x:V=1970 1980 1990 2000; y:V=12 11 14 13; w:V?=0.1 0.2 0.3 0.4; x0:d=1995', 'gsl_fit_wlinear, gsl_fit_linear_est')
def _(x, y, w, x0):
    n = same(x, y); p = D1(6)
    if w: same(x, w); ok(g.gsl_fit_wlinear(arr(x), 1, arr(w), 1, arr(y), 1, n, *p))
    else: ok(g.gsl_fit_linear(arr(x), 1, arr(y), 1, n, *p))
    c0, c1, a, b, c, q = map(val, p); y0, e = D1(2); g.gsl_fit_linear_est(x0, c0, c1, a, b, c, y0, e); r = [c0 + c1*t for t in x]; return {'c0': c0, 'c1': c1, 'standard error of c0': math.sqrt(a), 'standard error of c1': math.sqrt(c), 'covariance': b, 'chi-square' if w else 'sum of squared residuals': q, 'correlation': g.gsl_stats_correlation(arr(x), 1, arr(y), 1, n), 'y at x0': val(y0), 'error of y at x0': val(e), 'fit': tab('x y line residual', [(t, u, v, u - v) for t, u, v in zip(x, y, r)])}
@F('gsl_fit_mul', 'L8A1', 'Line through the origin y = c1 x by least squares, with weights if they are given', 'x:V=1 2 3 4; y:V=2.1 3.9 6.2 7.8; w:V?=', 'gsl_fit_wmul')
def _(x, y, w):
    n = same(x, y); p = D1(3)
    if w: same(x, w); ok(g.gsl_fit_wmul(arr(x), 1, arr(w), 1, arr(y), 1, n, *p))
    else: ok(g.gsl_fit_mul(arr(x), 1, arr(y), 1, n, *p))
    return {'c1': val(p[0]), 'standard error': math.sqrt(val(p[1])), 'chi-square' if w else 'sum of squared residuals': val(p[2])}
@F('gsl_multifit_linear', 'L8B1', 'Multiple linear regression y = X c, with weights if they are given. Each column of X is one term of the model', 'X:M=1 0 0/1 1 1/1 2 4/1 3 9/1 4 16; y:V=1.1 2.9 9.2 18.8 33.1; w:V?=; tolerance:d=2.2e-16', 'gsl_multifit_wlinear_tsvd, gsl_multifit_linear_tsvd, gsl_multifit_linear_residuals, gsl_multifit_linear_rcond')
def _(X, y, w, tol):
    x = mat(X); n, p = x.size1, x.size2; same(X, y)
    if n < p: raise ValueError('There must be at least as many observations as coefficients')
    c, C, q, k = vec([0.0]*p), zmat(p, p), D1()[0], ([0], 0); s = g.gsl_multifit_linear_alloc(n, p)
    if w: same(w, y); ok(g.gsl_multifit_wlinear_tsvd(x, vec(w), vec(y), tol, c, C, q, k, s))
    else: ok(g.gsl_multifit_linear_tsvd(x, vec(y), tol, c, C, q, k, s))
    r = vec([0.0]*n); g.gsl_multifit_linear_residuals(x, vec(y), c, r); t = g.gsl_stats_tss(arr(y), 1, n); R = rows(C); return {'coefficients': tab('term value standard_error', [(i + 1, lst(c)[i], math.sqrt(max(R[i][i], 0))) for i in range(p)]), 'chi-square': val(q), 'R^2': 1 - sum(z*z for z in lst(r))/t if t else math.nan, 'rank': k[0][0], 'reciprocal condition number': g.gsl_multifit_linear_rcond(s), 'residuals': lst(r), 'covariance': R}
@F('gsl_multifit_robust', 'L8B1', 'Robust linear regression, which reduces the influence of outliers', 'X:M=1 0/1 1/1 2/1 3/1 4/1 5; y:V=1 3 5 7 30 11; estimator:(bisquare|cauchy|fair|huber|ols|welsch)=bisquare', 'gsl_multifit_robust_alloc, gsl_multifit_robust_statistics')
def _(X, y, k):
    x = mat(X); n, p = x.size1, x.size2; same(X, y); w = g.gsl_multifit_robust_alloc(getattr(g, 'gsl_multifit_robust_' + k), n, p); c, C = vec([0.0]*p), zmat(p, p); s = g.gsl_multifit_robust(x, vec(y), c, C, w); ok(s, 11); t = g.gsl_multifit_robust_statistics(w); R = rows(C)
    return {'coefficients': tab('term value standard_error', [(i + 1, lst(c)[i], math.sqrt(max(R[i][i], 0))) for i in range(p)]), 'sigma': t.sigma, 'R^2': t.Rsq, 'adjusted R^2': t.adj_Rsq, 'iterations': t.numit, 'weights': lst(t.weights), 'residuals': lst(t.r)}
@F('gsl_multifit_linear_solve', 'D9', 'Regularized (ridge or Tikhonov) regression, with the parameter chosen by the L-curve or by generalized cross validation', 'X:M=1 1/1 1.0001/1 0.9999/1 1.0002; y:V=2 2.1 1.9 2.05; choice:(L-curve|cross validation|given)=L-curve; lambda:d=0.1; points:u=60', 'gsl_multifit_linear_svd, gsl_multifit_linear_lcurve, gsl_multifit_linear_lcorner, gsl_multifit_linear_gcv')
def _(X, y, k, lam, N):
    x = mat(X); n, p = x.size1, x.size2; same(X, y); limit(N, 1000)
    if N < 5: raise ValueError('Use at least 5 points')
    w = g.gsl_multifit_linear_alloc(n, p); ok(g.gsl_multifit_linear_svd(x, w)); a, r, e = (vec([0.0]*N) for _ in range(3)); ok(g.gsl_multifit_linear_lcurve(vec(y), a, r, e, w)); tb = tab('lambda residual_norm solution_norm', zip(lst(a), lst(r), lst(e)))
    if k[0] == 'L': i = ([0], 0); ok(g.gsl_multifit_linear_lcorner(r, e, i)); lam = lst(a)[i[0][0]]
    elif k[0] == 'c': l, G = D1(2); ok(g.gsl_multifit_linear_gcv(vec(y), vec([0.0]*N), vec([0.0]*N), l, G, w)); lam = val(l)
    c = vec([0.0]*p); rn, sn = D1(2); ok(g.gsl_multifit_linear_solve(lam, x, vec(y), c, rn, sn, w)); return {'lambda': lam, 'coefficients': lst(c), 'residual norm': val(rn), 'solution norm': val(sn), 'reciprocal condition number': g.gsl_multifit_linear_rcond(w), 'L-curve': tb}
@F('gsl_multilarge_linear_solve', 'L8B1', 'Least squares for systems with very many rows, by the normal equations or by tall-skinny QR', 'X:M=1 0/1 1/1 2/1 3/1 4/1 5; y:V=1 3 5 7.2 9 11; method:(tsqr|normal)=tsqr; lambda:d=0', 'gsl_multilarge_linear_alloc, gsl_multilarge_linear_accumulate, gsl_multilarge_linear_rcond')
def _(X, y, k, lam): x = mat(X); p = x.size2; same(X, y); w = g.gsl_multilarge_linear_alloc(getattr(g, 'gsl_multilarge_linear_' + k), p); ok(g.gsl_multilarge_linear_accumulate(x, vec(y), w)); c = vec([0.0]*p); r, s, q = D1(3); ok(g.gsl_multilarge_linear_solve(lam, c, r, s, w)); g.gsl_multilarge_linear_rcond(q, w); return {'coefficients': lst(c), 'residual norm': val(r), 'solution norm': val(s), 'reciprocal condition number': val(q)}
@F('gsl_multifit_nlinear', 'L8E1', 'Nonlinear least-squares fit of a model f(x; b) with parameters b[1], b[2], ... to data', 'f(x,n,b[]):f=b[1]*exp(-b[2]*x) + b[3]; x:V=0 1 2 3 4 5 6 7 8; y:V=6.02 4.05 2.83 2.11 1.66 1.41 1.24 1.16 1.08; b0:V=4 0.3 0; w:V?=; method:(lm|lmaccel|dogleg|ddogleg|subspace2D)=lm; solver:(qr|cholesky|mcholesky|svd)=qr; iterations:u=100; tolerance:d=1e-10', 'gsl_multifit_nlinear_alloc, gsl_multifit_nlinear_winit, gsl_multifit_nlinear_driver, gsl_multifit_nlinear_covar')
def _(f, x, y, b, w, k, sv, mx, tol):
    n = same(x, y); p = len(b)
    if n < p: raise ValueError('There must be at least as many data as parameters')
    def F_(v, q, r):
        B = _xs(v); rb, ro = r.data
        for i in range(n):
            z = f(x[i], p, B) - y[i]; rb[ro + i*r.stride] = z
            if z != z or abs(z) == math.inf: return 1
        return 0
    P = g.gsl_multifit_nlinear_default_parameters(); P.trs = getattr(g, 'gsl_multifit_nlinear_trs_' + k); P.solver = getattr(g, 'gsl_multifit_nlinear_solver_' + sv); s = g.gsl_multifit_nlinear_alloc(g.gsl_multifit_nlinear_trust, P, n, p); D = g.struct('gsl_multifit_nlinear_fdf'); D.f = F_; D.n, D.p = n, p; X = vec(b)
    if w: same(w, y)
    ok(g.gsl_multifit_nlinear_winit(X, vec(w), D, s) if w else g.gsl_multifit_nlinear_init(X, D, s)); info = ([0], 0); h = [[0] + list(b)[:8] + [g.gsl_blas_dnrm2(s.f)]]; st = g.gsl_multifit_nlinear_driver(mx, tol, tol, 0.0, lambda i, q, t: h.append([i] + lst(t.x)[:8] + [g.gsl_blas_dnrm2(t.f)]) if i else None, None, info, s)
    C = zmat(p, p); g.gsl_multifit_nlinear_covar(s.J, 0.0, C); q = g.gsl_blas_dnrm2(s.f)**2; dof = max(n - p, 1); sc = 1.0 if w else q/dof; B = lst(s.x); R = rows(C); o = {'parameters': tab('parameter value standard_error', [(i + 1, B[i], math.sqrt(max(sc*R[i][i], 0))) for i in range(p)]), 'chi-square' if w else 'sum of squared residuals': q, 'degrees of freedom': n - p, 'iterations': s.niter, 'reason for stopping': {1: 'small step', 2: 'small gradient'}.get(info[0][0], message(st) if st else 'converged')}
    o['fit'] = tab('x y model residual', [(a, c, f(a, p, B), c - f(a, p, B)) for a, c in zip(x, y)]); o['history'] = Table(['iteration'] + ['b%d' % (i + 1) for i in range(min(p, 8))] + ['norm'], h); return o
# ================================================================ statistics
@F('gsl_rstat_add', 'L1A1', 'Summary of a sample: mean, variance, skewness, kurtosis, median, quartiles and extreme values', 'x:V=17.2 18.1 16.5 18.3 12.6 15.9 17.7; p:d=0.9', 'gsl_rstat_alloc, gsl_rstat_quantile, gsl_rstat_mean, gsl_rstat_sd')
def _(x, p):
    w = g.gsl_rstat_alloc(); [g.gsl_rstat_add(float(a), w) for a in x]; f = lambda k: getattr(g, 'gsl_rstat_' + k)(w); s = arr(sorted(x)); n = len(x); q = lambda t: g.gsl_stats_quantile_from_sorted_data(s, 1, n, t)
    return {'n': n, 'mean': f('mean'), 'variance': f('variance'), 'standard deviation': f('sd'), 'standard error of the mean': f('sd_mean'), 'root mean square': f('rms'), 'skewness': f('skew'), 'kurtosis': f('kurtosis'), 'minimum': f('min'), 'first quartile': q(0.25), 'median': q(0.5), 'third quartile': q(0.75), 'maximum': f('max'), 'quantile p': q(p)}
@F('gsl_wrstat_add', 'L1A1', 'Summary of a weighted sample', 'x:V=17.2 18.1 16.5 18.3 12.6; w:V=1 2 1 0.5 3; p:d=0.9', 'gsl_wrstat_alloc, gsl_wrstat_quantile, gsl_wrstat_neff')
def _(x, w, p): same(x, w); s = g.gsl_wrstat_alloc(); [ok(g.gsl_wrstat_add(float(b), float(a), s)) for a, b in zip(x, w)]; f = lambda k: getattr(g, 'gsl_wrstat_' + k)(s); return {'mean': f('mean'), 'variance': f('variance'), 'standard deviation': f('sd'), 'standard error of the mean': f('sd_mean'), 'effective number of data': f('neff'), 'skewness': f('skew'), 'kurtosis': f('kurtosis'), 'minimum': f('min'), 'median': f('median'), 'maximum': f('max'), 'quantile p': g.gsl_wrstat_quantile(p, s)}
@F('gsl_rstat_quantile_add', 'L1A1', 'Estimate of one quantile without storing the data (P-square algorithm)', 'x:V=1 5 2 8 7 3 9 4 6 10; p:d=0.5', 'gsl_rstat_quantile_alloc, gsl_rstat_quantile_get')
def _(x, p): w = g.gsl_rstat_quantile_alloc(p); [g.gsl_rstat_quantile_add(float(a), w) for a in x]; return {'quantile': g.gsl_rstat_quantile_get(w)}
@F('gsl_movstat', 'L10A1', 'Statistics of a window that moves along a series', 'x:V=1 3 2 5 9 4 6 8 7 12 10; statistic:(mean|median|min|max|sum|sd|variance|mad|Sn|Qn)=mean; before:u=1; after:u=1; ends:(truncate|repeat the end value|zeros)=truncate', 'gsl_movstat_alloc2, gsl_movstat_mean, gsl_movstat_median')
def _(x, k, a, b, e): n = len(x); w = g.gsl_movstat_alloc2(a, b); y = vec([0.0]*n); m = {'t': 2, 'r': 1, 'z': 0}[e[0]]; ok(g.gsl_movstat_mad(m, vec(x), vec([0.0]*n), y, w) if k == 'mad' else getattr(g, 'gsl_movstat_' + k)(m, vec(x), y, w)); return {'result': tab('position x result', [(i + 1, p, q) for i, (p, q) in enumerate(zip(x, lst(y)))])}
@F('gsl_filter', 'L10A1', 'Digital filters for a series: Gaussian smoothing, moving median, recursive median', 'x:V=1 3 2 5 9 4 6 8 7 12 10; filter:(gaussian|median|rmedian)=gaussian; window:u=5; alpha:d=2.5; derivative order:u=0; ends:(repeat the end value|zeros|truncate)=repeat the end value', 'gsl_filter_gaussian, gsl_filter_median, gsl_filter_rmedian')
def _(x, k, K, al, o, e): n = len(x); w = getattr(g, 'gsl_filter_%s_alloc' % k)(limit(K, 1001, 'The window')); y = vec([0.0]*n); m = {'t': 2, 'r': 1, 'z': 0}[e[0]]; ok(g.gsl_filter_gaussian(m, al, o, vec(x), y, w) if k[0] == 'g' else getattr(g, 'gsl_filter_' + k)(m, vec(x), y, w)); return {'result': tab('position x result', [(i + 1, p, q) for i, (p, q) in enumerate(zip(x, lst(y)))])}
@F('gsl_filter_impulse', 'L10A1', 'Impulse detection filter, which finds and replaces outliers in a series', 'x:V=1 1.2 0.9 1.1 9 1 0.8 1.1 -7 1 1.2; window:u=5; threshold:d=3; scale:(MAD|IQR|Sn|Qn)=MAD', 'gsl_filter_impulse_alloc')
def _(x, K, t, s): n = len(x); w = g.gsl_filter_impulse_alloc(limit(K, 1001, 'The window')); y, md, sg = (vec([0.0]*n) for _ in range(3)); c = ([0], 0); o = g.gsl_vector_int_alloc(n); ok(g.gsl_filter_impulse(2, ['MAD', 'IQR', 'Sn', 'Qn'].index(s), t, vec(x), y, md, sg, c, o, w)); return {'outliers': c[0][0], 'result': tab('position x result median scale outlier', zip(range(1, n + 1), x, lst(y), lst(md), lst(sg), o.data[0][:n]))}
@F('gsl_histogram_increment', 'L3', 'Histogram of a sample with uniform bins, with its mean and standard deviation and the cumulative distribution', 'x:V=1.2 2.3 2.9 3.1 3.3 3.8 4.1 4.4 5.2 6.7; bins:u=6; from:d=1; to:d=7; w:V?=', 'gsl_histogram_alloc, gsl_histogram_accumulate, gsl_histogram_mean, gsl_histogram_sigma, gsl_histogram_pdf_init')
def _(x, n, a, b, w):
    h = g.gsl_histogram_alloc(limit(n, 5000, 'The number of bins')); ok(g.gsl_histogram_set_ranges_uniform(h, a, b)); w = w or [1.0]*len(x); same(x, w); out = sum(1 for p, q in zip(x, w) if not a <= p < b)
    for p, q in zip(x, w):
        if a <= p < b: g.gsl_histogram_accumulate(h, float(p), float(q))
    t = g.gsl_histogram_sum(h); r = h.range_[0]; c = 0; T = []
    for i in range(n): c += h.bin[0][i]; T.append(((r[i] + r[i+1])/2, h.bin[0][i], c/t if t else 0.0, r[i], r[i+1]))
    return {'mean': g.gsl_histogram_mean(h), 'standard deviation': g.gsl_histogram_sigma(h), 'sum of the bins': t, 'values outside the range': out, 'histogram': tab('centre count cumulative from to', T)}
@F('gsl_histogram2d_increment', 'L3', 'Two-dimensional histogram of pairs, with means, deviations and covariance', 'x:V=0.1 0.4 0.6 0.9 0.5; y:V=0.2 0.5 0.7 0.8 0.4; x bins:u=3; y bins:u=3; xmin:d=0; xmax:d=1; ymin:d=0; ymax:d=1', 'gsl_histogram2d_alloc, gsl_histogram2d_cov')
def _(x, y, n, m, a, b, c, d): same(x, y); limit(n*m, 40000, 'The number of bins'); h = g.gsl_histogram2d_alloc(n, m); ok(g.gsl_histogram2d_set_ranges_uniform(h, a, b, c, d)); [g.gsl_histogram2d_increment(h, float(p), float(q)) for p, q in zip(x, y) if a <= p < b and c <= q < d]; f = lambda k: getattr(g, 'gsl_histogram2d_' + k)(h); return {'mean of x': f('xmean'), 'mean of y': f('ymean'), 'deviation of x': f('xsigma'), 'deviation of y': f('ysigma'), 'covariance': f('cov'), 'counts (x in rows, y in columns)': [h.bin[0][i*m:i*m+m] for i in range(n)]}
@F('gsl_sort', 'N6A1B', 'Sorting of data in ascending order, with the permutation, the ranks and the k smallest and largest values', 'x:V=3.2 1.5 4.8 2.1 9.9 0.3; k:u=3', 'gsl_sort_index, gsl_sort_smallest, gsl_sort_largest, gsl_permutation_inverse')
def _(x, k):
    n = len(x); d = arr(x); g.gsl_sort(d, 1, n); p = g.gsl_permutation_alloc(n); g.gsl_sort_index(p.data, arr(x), 1, n); r = g.gsl_permutation_alloc(n); g.gsl_permutation_inverse(r, p); k = min(k, n); a, b = zeros(max(k, 1)), zeros(max(k, 1)); g.gsl_sort_smallest(a, k, arr(x), 1, n); g.gsl_sort_largest(b, k, arr(x), 1, n); return {'sorted': d[0], 'positions (from 1)': [i + 1 for i in plst(p)], 'ranks (from 1)': [i + 1 for i in plst(r)], 'smallest': a[0][:k], 'largest': b[0][:k]}
# ================================================================ combinatorics
def _enum(kind, n, k, mx): limit(mx, 5000, 'The number of rows')
@F('gsl_permutation_next', 'C1', 'Permutations of 0, 1, ..., n - 1 in lexicographic order', 'n:u=3; maximum:u=100', 'gsl_permutation_calloc')
def _(n, mx):
    limit(n, 50, 'n'); limit(mx, 5000, 'The maximum'); p = g.gsl_permutation_calloc(n); r = [plst(p)]
    while len(r) < mx and g.gsl_permutation_next(p) == 0: r.append(plst(p))
    return {'number listed': len(r), 'permutations': r}
for _k, _t in (('combination', 'Combinations of k different numbers'), ('multiset', 'Multisets of k numbers, with repetition,')):
    @F('gsl_%s_next' % _k, 'C1', _t + ' taken from 0, 1, ..., n - 1, in lexicographic order', 'n:u=4; k:u=2; maximum:u=200', 'gsl_%s_calloc' % _k)
    def _(n, k, mx, w=_k):
        limit(n, 1000, 'n'); limit(mx, 5000, 'The maximum')
        if not 1 <= k <= (n if w[0] == 'c' else 100): raise ValueError('k is not valid')
        c = getattr(g, 'gsl_%s_calloc' % w)(n, k); q = lambda: list(c.data[0][:k]); r = [q()]
        while len(r) < mx and getattr(g, 'gsl_%s_next' % w)(c) == 0: r.append(q())
        return {'number listed': len(r), 'list': r}
@F('gsl_permutation_canonical_cycles', 'C1', 'Cycle form, inverse, inversions and number of cycles of a permutation of 0, 1, ..., n - 1', 'p:VI=2 4 3 0 1', 'gsl_permutation_linear_to_canonical, gsl_permutation_inverse, gsl_permutation_inversions')
def _(x): p = perm(x); q, r = perm(x), perm(x); g.gsl_permutation_linear_to_canonical(q, p); g.gsl_permutation_inverse(r, p); return {'cycles': g.gsl_permutation_linear_cycles(p), 'canonical form': plst(q), 'inverse': plst(r), 'inversions': g.gsl_permutation_inversions(p)}
# ================================================================ random numbers
@F('gsl_rng_uniform', 'L6A21', 'Uniform random numbers in 0 <= x < 1 from the generators of the library', 'generator:' + RNG + '; count:u=20', 'gsl_rng_alloc, gsl_rng_set, gsl_rng_get')
def _(k, s, n): r = rng(k, s); return {'x': [g.gsl_rng_uniform(r) for _ in range(limit(n, 5000, 'The count'))]}
@F('gsl_rng_uniform_int', 'L6A21', 'Random integers from 0 to m - 1, all with the same probability', 'generator:' + RNG + '; m:u=6; count:u=20')
def _(k, s, m, n): r = rng(k, s); limit(m, 2**31, 'm'); return {'x': [g.gsl_rng_uniform_int(r, m) for _ in range(limit(n, 5000, 'The count'))]}
@F('gsl_qrng_get', 'L6B21', 'Quasi-random points that fill the unit cube evenly', 'sequence:(sobol|halton|reversehalton|niederreiter_2)=sobol; dimension:u=2; points:u=50', 'gsl_qrng_alloc')
def _(k, d, n):
    q = g.gsl_qrng_alloc(getattr(g, 'gsl_qrng_' + k), d)
    if q is None: raise ValueError('This sequence does not exist in %d dimensions' % d)
    r = []
    for _ in range(limit(n, 5000)): v = zeros(d); g.gsl_qrng_get(q, v); r.append(v[0])
    return {'points': Table(['x%d' % (i + 1) for i in range(d)], r)}
def _hst(x, n=20):
    lo, up = min(x), max(x)
    if lo == up: return Table(['centre', 'count'], [(lo, len(x))])
    c = [0]*n
    for a in x: c[min(int((a - lo)/(up - lo)*n), n - 1)] += 1
    return Table(['centre', 'count'], [(lo + (i + 0.5)*(up - lo)/n, q) for i, q in enumerate(c)])
DIST = {'gaussian': 'Gaussian|sigma:d=1', 'ugaussian_tail': 'upper tail of the unit Gaussian|a:d=1.5', 'gaussian_tail': 'upper tail of the Gaussian|a:d=1.5; sigma:d=1', 'exponential': 'exponential|mu:d=2', 'laplace': 'Laplace|a:d=1', 'exppow': 'exponential power|a:d=1; b:d=2.5', 'cauchy': 'Cauchy|a:d=1', 'rayleigh': 'Rayleigh|sigma:d=1', 'rayleigh_tail': 'Rayleigh tail|a:d=1; sigma:d=0.5', 'landau': 'Landau|', 'levy': 'Levy alpha-stable|c:d=1; alpha:d=1.5', 'levy_skew': 'Levy skew alpha-stable|c:d=1; alpha:d=1.5; beta:d=0.5', 'gamma': 'gamma|a:d=2; b:d=1.5', 'flat': 'uniform|a:d=1; b:d=3', 'lognormal': 'lognormal|zeta:d=0; sigma:d=0.5', 'chisq': 'chi-squared|nu:d=3', 'fdist': 'F|nu1:d=3; nu2:d=8', 'tdist': 't of Student|nu:d=5', 'beta': 'beta|a:d=2; b:d=3', 'logistic': 'logistic|a:d=1', 'pareto': 'Pareto|a:d=3; b:d=2', 'weibull': 'Weibull|a:d=1; b:d=2', 'gumbel1': 'type-1 Gumbel|a:d=1; b:d=1', 'gumbel2': 'type-2 Gumbel|a:d=3; b:d=1', 'poisson': 'Poisson|mu:d=4', 'bernoulli': 'Bernoulli|p:d=0.3', 'binomial': 'binomial|p:d=0.3; n:u=10', 'negative_binomial': 'negative binomial|p:d=0.4; n:d=5', 'pascal': 'Pascal|p:d=0.4; n:u=5', 'geometric': 'geometric|p:d=0.3', 'hypergeometric': 'hypergeometric|n1:u=5; n2:u=20; t:u=6', 'logarithmic': 'logarithmic|p:d=0.6'}
for _k, _v in DIST.items():
    _t, _p = _v.split('|')
    @F('gsl_ran_' + _k, 'L6A', 'Random numbers with the %s distribution, with a summary and a histogram' % _t, (_p + '; ' if _p else '') + 'count:u=200; generator:' + RNG)
    def _(*a, k=_k):
        *p, n, gen, seed = a; r = rng(gen, seed); f = getattr(g, 'gsl_ran_' + k); x = [f(r, *p) for _ in range(limit(n, 20000, 'The count'))]; y = arr(x); w = 1; return {'mean': g.gsl_stats_mean(y, 1, n), 'standard deviation': g.gsl_stats_sd(y, 1, n) if n > 1 else 0.0, 'minimum': min(x), 'maximum': max(x), 'histogram': _hst(x), 'x': x[:5000]}
@F('gsl_ran_multivariate_gaussian', 'L6B', 'Random vectors with a multivariate Gaussian distribution of given mean and covariance matrix', 'mean:V=1 2; covariance:M=2 0.5/0.5 1; count:u=100; generator:' + RNG, 'gsl_linalg_cholesky_decomp1, gsl_ran_multivariate_gaussian_mean, gsl_ran_multivariate_gaussian_vcov')
def _(m, C, n, k, s):
    d = square(C); same(m, C); L = mat(C); ok(g.gsl_linalg_cholesky_decomp1(L)); r = rng(k, s); X = []
    for _ in range(limit(n, 5000, 'The count')): v = vec([0.0]*d); g.gsl_ran_multivariate_gaussian(r, vec(m), L, v); X.append(lst(v))
    o = {'sample': Table(['x%d' % (i + 1) for i in range(d)], X)}
    if n > d: a, c = vec([0.0]*d), zmat(d, d); g.gsl_ran_multivariate_gaussian_mean(mat(X), a); g.gsl_ran_multivariate_gaussian_vcov(mat(X), c); o = {'sample mean': lst(a), 'sample covariance': rows(c), **o}
    return o
@F('gsl_ran_dirichlet', 'L6B', 'Random vectors with the Dirichlet distribution, with their probability density', 'alpha:V=2 3 5; count:u=20; generator:' + RNG, 'gsl_ran_dirichlet_pdf')
def _(a, n, k, s):
    r = rng(k, s); d = len(a); X = []
    for _ in range(limit(n, 5000, 'The count')): t = zeros(d); g.gsl_ran_dirichlet(r, d, arr(a), t); X.append(t[0] + [g.gsl_ran_dirichlet_pdf(d, arr(a), t)])
    return {'sample': Table(['x%d' % (i + 1) for i in range(d)] + ['density'], X)}
@F('gsl_ran_multinomial', 'L6B', 'Random vectors with the multinomial distribution, with their probability', 'p:V=0.2 0.3 0.5; trials:u=20; count:u=20; generator:' + RNG, 'gsl_ran_multinomial_pdf')
def _(p, N, n, k, s):
    r = rng(k, s); d = len(p); X = []
    for _ in range(limit(n, 5000, 'The count')): t = ([0]*d, 0); g.gsl_ran_multinomial(r, d, N, arr(p), t); X.append(t[0] + [g.gsl_ran_multinomial_pdf(d, arr(p), t)])
    return {'sample': Table(['n%d' % (i + 1) for i in range(d)] + ['probability'], X)}
@F('gsl_ran_discrete', 'L6A', 'Random numbers 1, 2, ..., K with given probabilities (Walker algorithm)', 'p:V=0.59 0.4 0.01; count:u=200; generator:' + RNG, 'gsl_ran_discrete_preproc, gsl_ran_discrete_pdf')
def _(p, n, k, s): t = g.gsl_ran_discrete_preproc(len(p), arr(p)); r = rng(k, s); x = [g.gsl_ran_discrete(r, t) + 1 for _ in range(limit(n, 20000, 'The count'))]; return {'frequencies': tab('value probability count', [(i + 1, g.gsl_ran_discrete_pdf(i, t), x.count(i + 1)) for i in range(len(p))]), 'x': x[:5000]}
@F('gsl_ran_dir_nd', 'L6B', 'Random directions: unit vectors spread evenly over the sphere in n dimensions', 'dimension:u=3; count:u=50; generator:' + RNG, 'gsl_ran_dir_2d, gsl_ran_dir_3d')
def _(d, n, k, s):
    r = rng(k, s); limit(d, 1000, 'The dimension'); X = []
    for _ in range(limit(n, 5000, 'The count')): v = zeros(d); g.gsl_ran_dir_nd(r, d, v); X.append(v[0])
    return {'directions': Table(['x%d' % (i + 1) for i in range(d)], X)}
@F('gsl_ran_shuffle', 'L6A', 'Random order of a list, and random samples taken from it without and with replacement', 'x:V=1 2 3 4 5 6 7 8 9 10; k:u=4; generator:' + RNG, 'gsl_ran_choose, gsl_ran_sample')
def _(x, k, gen, s):
    n = len(x); r = rng(gen, s)
    if not 1 <= k <= n: raise ValueError('k must be between 1 and the number of values')
    a = arr(x); g.gsl_ran_shuffle(r, a, n, 8); b, c = zeros(k), zeros(k); g.gsl_ran_choose(r, b, k, arr(x), n, 8); g.gsl_ran_sample(r, c, k, arr(x), n, 8); return {'shuffled': a[0], 'k values without replacement': b[0], 'k values with replacement': c[0]}
@F('gsl_ran_wishart', 'L6B', 'Random matrix with the Wishart distribution for a scale matrix and degrees of freedom', 'V:M=2 0.5/0.5 1; degrees of freedom:d=5; generator:' + RNG, 'gsl_linalg_cholesky_decomp1')
def _(V, df, k, s): n = square(V); L = mat(V); ok(g.gsl_linalg_cholesky_decomp1(L)); X = zmat(n, n); ok(g.gsl_ran_wishart(rng(k, s), df, L, X, zmat(n, n))); return {'matrix': rows(X)}
