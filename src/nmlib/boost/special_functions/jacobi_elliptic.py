"""jacobi_elliptic

Copyright John Maddock 2012.

Translated from boost/math/special_functions/jacobi_elliptic.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

_function_59 = None
def function_59():
    global _function_59
    if _function_59 is None:
        _function_59 = 'boost::math::jacobi_elliptic<%1%>(%1%)'
    return _function_59
def jacobi_recurse(x, k, anm1, bnm1, N):
    N += 1
    Tn = 0.0
    cn = (anm1 - bnm1)/2.0
    an = (anm1 + bnm1)/2.0
    if cn < 2.220446049250313e-16:
        Tn = _ldexp(1.0, _s32(N)) * x * an
    else:
        Tn = jacobi_recurse(x, k, an, _sqrt(anm1 * bnm1), N)
    return (Tn + _asin(_div(cn, an) * _sin(Tn)))/2.0
def jacobi_imp(x, k, cn, dn, function):
    if k < 0.0:
        return _wr((dn[0], dn[1]), _wr((cn[0], cn[1]), _raise_domain_error(function, 'Modulus k must be positive but got %1%.', k)))
    if k > 1.0:
        xp = x * k
        kp = _div(1.0, k)
        snp = 0.0
        cnp = [0.0]
        dnp = [0.0]
        snp = jacobi_imp(xp, kp, (cnp, 0), (dnp, 0), function)
        cn[0][cn[1]] = dnp[0]
        dn[0][dn[1]] = cnp[0]
        return snp * kp
    if x == 0.0:
        cn[0][cn[1]] = _wr((dn[0], dn[1]), 1.0)
        return 0.0
    if k == 0.0:
        cn[0][cn[1]] = _cos(x)
        dn[0][dn[1]] = 1.0
        return _sin(x)
    if k == 1.0:
        cn[0][cn[1]] = _wr((dn[0], dn[1]), _div(1.0, _cosh(x)))
        return _tanh(x)
    if k < 0.0001220703125:
        su = _sin(x)
        cu = _cos(x)
        m = k * k
        dn[0][dn[1]] = 1.0 - (m * su * su)/2.0
        cn[0][cn[1]] = cu + (m * (x - su * cu) * su)/4.0
        return su - (m * (x - su * cu) * cu)/4.0
    kc = 1.0 - k
    k_prime = _sqrt(1.0 - k * k) if k < 0.5 else _sqrt(2.0 * kc - kc * kc)
    T0 = jacobi_recurse(x, k, 1.0, k_prime, 0)
    sn = _sin(T0)
    c = _cos(T0)
    cn[0][cn[1]] = c
    dn[0][dn[1]] = _sqrt(c * c + k_prime * k_prime * sn * sn)
    return sn
def jacobi_elliptic(k, theta, pcn, pdn):
    sn = 0.0
    cn = [0.0]
    dn = [0.0]
    sn = jacobi_imp(theta, k, (cn, 0), (dn, 0), function_59())
    if pcn is not None:
        pcn[0][pcn[1]] = checked_narrowing_cast(cn[0], function_59())
    if pdn is not None:
        pdn[0][pdn[1]] = checked_narrowing_cast(dn[0], function_59())
    return checked_narrowing_cast(sn, function_59())
def jacobi_elliptic_2(k, theta, pcn, pdn):
    return jacobi_elliptic(k, theta, pcn, pdn)
def jacobi_sn(k, theta):
    return jacobi_elliptic(k, theta, None, None)
def jacobi_sn_2(k, theta):
    return jacobi_sn(k, theta)
def jacobi_cn(k, theta):
    cn = [0.0]
    jacobi_elliptic(k, theta, (cn, 0), None)
    return cn[0]
def jacobi_cn_2(k, theta):
    return jacobi_cn(k, theta)
def jacobi_dn(k, theta):
    dn = [0.0]
    jacobi_elliptic(k, theta, None, (dn, 0))
    return dn[0]
def jacobi_dn_2(k, theta):
    return jacobi_dn(k, theta)
def jacobi_cd(k, theta):
    cn = [0.0]
    dn = [0.0]
    jacobi_elliptic(k, theta, (cn, 0), (dn, 0))
    return _div(cn[0], dn[0])
def jacobi_cd_2(k, theta):
    return jacobi_cd(k, theta)
def jacobi_dc(k, theta):
    cn = [0.0]
    dn = [0.0]
    jacobi_elliptic(k, theta, (cn, 0), (dn, 0))
    return _div(dn[0], cn[0])
def jacobi_dc_2(k, theta):
    return jacobi_dc(k, theta)
def jacobi_ns(k, theta):
    return _div(1.0, jacobi_elliptic(k, theta, None, None))
def jacobi_ns_2(k, theta):
    return jacobi_ns(k, theta)
def jacobi_sd(k, theta):
    sn = 0.0
    dn = [0.0]
    sn = jacobi_elliptic(k, theta, None, (dn, 0))
    return _div(sn, dn[0])
def jacobi_sd_2(k, theta):
    return jacobi_sd(k, theta)
def jacobi_ds(k, theta):
    sn = 0.0
    dn = [0.0]
    sn = jacobi_elliptic(k, theta, None, (dn, 0))
    return _div(dn[0], sn)
def jacobi_ds_2(k, theta):
    return jacobi_ds(k, theta)
def jacobi_nc(k, theta):
    return _div(1.0, jacobi_cn(k, theta))
def jacobi_nc_2(k, theta):
    return jacobi_nc(k, theta)
def jacobi_nd(k, theta):
    return _div(1.0, jacobi_dn(k, theta))
def jacobi_nd_2(k, theta):
    return jacobi_nd(k, theta)
def jacobi_sc(k, theta):
    sn = 0.0
    cn = [0.0]
    sn = jacobi_elliptic(k, theta, (cn, 0), None)
    return _div(sn, cn[0])
def jacobi_sc_2(k, theta):
    return jacobi_sc(k, theta)
def jacobi_cs(k, theta):
    sn = 0.0
    cn = [0.0]
    sn = jacobi_elliptic(k, theta, (cn, 0), None)
    return _div(cn[0], sn)
def jacobi_cs_2(k, theta):
    return jacobi_cs(k, theta)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
