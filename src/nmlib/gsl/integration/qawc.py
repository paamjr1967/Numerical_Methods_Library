"""Translated from integration/qawc.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _i32, _log, _ps
from .._types import gsl_function_struct

class fn_cauchy_params(_Struct):
    __slots__ = ('function', 'singularity')

    def __init__(self, function=None, singularity=0.0):
        self.function = function
        self.singularity = singularity

    def copy(self):
        return fn_cauchy_params(self.function, self.singularity)

def initialise(workspace, a, b):
    workspace.size = 0
    workspace.nrmax = 0
    workspace.i = 0
    workspace.alist[0][workspace.alist[1]] = a
    workspace.blist[0][workspace.blist[1]] = b
    workspace.rlist[0][workspace.rlist[1]] = 0.0
    workspace.elist[0][workspace.elist[1]] = 0.0
    workspace.order[0][workspace.order[1]] = 0
    workspace.level[0][workspace.level[1]] = 0
    workspace.maximum_level = 0

def set_initial_result(workspace, result, error):
    workspace.size = 1
    workspace.rlist[0][workspace.rlist[1]] = result
    workspace.elist[0][workspace.elist[1]] = error

def qpsrt(workspace):
    last = workspace.size - 1 & 18446744073709551615
    limit = workspace.limit
    elist = workspace.elist
    elist_b, elist_o = elist or _N
    order = workspace.order
    order_b, order_o = order or _N
    i_nrmax = workspace.nrmax
    i_maxerr = order_b[order_o + i_nrmax]
    if last < 2:
        order_b[order_o] = 0
        order_b[order_o + 1] = 1
        workspace.i = i_maxerr
        return
    errmax = elist_b[elist_o + i_maxerr]
    while i_nrmax > 0 and errmax > elist_b[elist_o + order_b[order_o + (i_nrmax - 1)]]:
        order_b[order_o + i_nrmax] = order_b[order_o + (i_nrmax - 1)]
        i_nrmax = i_nrmax - 1 & 18446744073709551615
    if last < limit // 2 + 2:
        top = last
    else:
        top = _i32(limit - last + 1)
    i = i_nrmax + 1
    while i < top and errmax < elist_b[elist_o + order_b[order_o + i]]:
        order_b[order_o + (i - 1)] = order_b[order_o + i]
        i += 1
    order_b[order_o + (i - 1)] = i_maxerr
    errmin = elist_b[elist_o + last]
    k = top - 1
    while k > i - 2 and errmin >= elist_b[elist_o + order_b[order_o + k]]:
        order_b[order_o + (k + 1)] = order_b[order_o + k]
        k -= 1
    order_b[order_o + (k + 1)] = last
    i_maxerr = order_b[order_o + i_nrmax]
    workspace.i = i_maxerr
    workspace.nrmax = i_nrmax

def update(workspace, a1, b1, area1, error1, a2, b2, area2, error2):
    alist = workspace.alist
    alist_b, alist_o = alist or _N
    blist = workspace.blist
    blist_b, blist_o = blist or _N
    rlist = workspace.rlist
    rlist_b, rlist_o = rlist or _N
    elist = workspace.elist
    elist_b, elist_o = elist or _N
    level = workspace.level
    level_b, level_o = level or _N
    i_max = workspace.i
    i_new = workspace.size
    new_level = workspace.level[0][workspace.level[1] + i_max] + 1
    if error2 > error1:
        alist_b[alist_o + i_max] = a2
        rlist_b[rlist_o + i_max] = area2
        elist_b[elist_o + i_max] = error2
        level_b[level_o + i_max] = new_level
        alist_b[alist_o + i_new] = a1
        blist_b[blist_o + i_new] = b1
        rlist_b[rlist_o + i_new] = area1
        elist_b[elist_o + i_new] = error1
        level_b[level_o + i_new] = new_level
    else:
        blist_b[blist_o + i_max] = b1
        rlist_b[rlist_o + i_max] = area1
        elist_b[elist_o + i_max] = error1
        level_b[level_o + i_max] = new_level
        alist_b[alist_o + i_new] = a2
        blist_b[blist_o + i_new] = b2
        rlist_b[rlist_o + i_new] = area2
        elist_b[elist_o + i_new] = error2
        level_b[level_o + i_new] = new_level
    workspace.size += 1
    if new_level > workspace.maximum_level:
        workspace.maximum_level = new_level
    qpsrt(workspace)

def retrieve(workspace, a, b, r, e):
    i = workspace.i
    alist = workspace.alist
    blist = workspace.blist
    rlist = workspace.rlist
    elist = workspace.elist
    a[0][a[1]] = alist[0][alist[1] + i]
    b[0][b[1]] = blist[0][blist[1] + i]
    r[0][r[1]] = rlist[0][rlist[1] + i]
    e[0][e[1]] = elist[0][elist[1] + i]

def sum_results(workspace):
    rlist = workspace.rlist
    rlist_b, rlist_o = rlist or _N
    n = workspace.size
    result_sum = 0.0
    for k in range(n):
        result_sum += rlist_b[rlist_o + k]
    return result_sum

def subinterval_too_small(a1, a2, b2):
    e = 2.220446049250313e-16
    u = 2.2250738585072014e-308
    tmp = (1.0 + 100.0 * e) * (abs(a2) + 1000.0 * u)
    status = 1 if abs(a1) <= tmp and abs(b2) <= tmp else 0
    return status

def qc25c(f, a, b, c, result, abserr, err_reliable):
    cc = _fdiv(2.0 * c - b - a, b - a)
    if abs(cc) > 1.1:
        resabs = [0.0]
        resasc = [0.0]
        weighted_function = gsl_function_struct()
        fn_params = fn_cauchy_params()
        fn_params.function = f
        fn_params.singularity = c
        weighted_function.function = fn_cauchy
        weighted_function.params = fn_params
        gsl_integration_qk15(weighted_function, a, b, result, abserr, (resabs, 0), (resasc, 0))
        if abserr[0][abserr[1]] == resasc[0]:
            err_reliable[0][err_reliable[1]] = 0
        else:
            err_reliable[0][err_reliable[1]] = 1
        return
    else:
        cheb12 = [0.0] * 13
        cheb24 = [0.0] * 25
        moment = [0.0] * 25
        res12 = 0.0
        res24 = 0.0
        gsl_integration_qcheb(f, a, b, (cheb12, 0), (cheb24, 0))
        compute_moments(cc, (moment, 0))
        for i in range(13):
            res12 += cheb12[i] * moment[i]
        for i in range(25):
            res24 += cheb24[i] * moment[i]
        result[0][result[1]] = res24
        abserr[0][abserr[1]] = abs(res24 - res12)
        err_reliable[0][err_reliable[1]] = 0
        return

def fn_cauchy(x, params):
    p = _ps(params, fn_cauchy_params)
    f = p.function
    c = p.singularity
    return _fdiv(f.function(x, f.params), x - c)

def compute_moments(cc, moment):
    moment_b, moment_o = moment or _N
    a0 = _log(abs(_fdiv(1.0 - cc, 1.0 + cc)))
    a1 = 2.0 + a0 * cc
    moment_b[moment_o] = a0
    moment_b[moment_o + 1] = a1
    for k in range(2, 25):
        if k % 2 == 0:
            a2 = 2.0 * cc * a1 - a0
        else:
            km1 = k - 1.0
            a2 = 2.0 * cc * a1 - a0 - _fdiv(4.0, km1 * km1 - 1.0)
        moment_b[moment_o + k] = a2
        a0 = a1
        a1 = a2

def gsl_integration_qawc(f, a, b, c, epsabs, epsrel, limit, workspace, result, abserr):
    result0 = [0.0]
    abserr0 = [0.0]
    iteration = 0
    roundoff_type1 = 0
    roundoff_type2 = 0
    error_type = 0
    err_reliable = [0]
    sign = 1
    result[0][result[1]] = 0.0
    abserr[0][abserr[1]] = 0.0
    if limit > workspace.limit:
        gsl_error('iteration limit exceeds available workspace', 4)
        return 4
    if b < a:
        lower = b
        higher = a
        sign = -1
    else:
        lower = a
        higher = b
    initialise(workspace, lower, higher)
    if epsabs <= 0.0 and (epsrel < 1.1102230246251565e-14 or epsrel < 5e-29):
        gsl_error('tolerance cannot be achieved with given epsabs and epsrel', 13)
        return 13
    if c == a or c == b:
        gsl_error('cannot integrate with singularity on endpoint', 4)
        return 4
    qc25c(f, lower, higher, c, (result0, 0), (abserr0, 0), (err_reliable, 0))
    set_initial_result(workspace, result0[0], abserr0[0])
    tolerance = epsabs if epsabs > epsrel * abs(result0[0]) else epsrel * abs(result0[0])
    if abserr0[0] < tolerance and abserr0[0] < 0.01 * abs(result0[0]):
        result[0][result[1]] = sign * result0[0]
        abserr[0][abserr[1]] = abserr0[0]
        return 0
    elif limit == 1:
        result[0][result[1]] = sign * result0[0]
        abserr[0][abserr[1]] = abserr0[0]
        gsl_error('a maximum of one iteration was insufficient', 11)
        return 11
    area = result0[0]
    errsum = abserr0[0]
    iteration = 1
    while True:
        a_i = [0.0]
        b_i = [0.0]
        r_i = [0.0]
        e_i = [0.0]
        area1 = [0.0]
        area2 = [0.0]
        area12 = 0.0
        error1 = [0.0]
        error2 = [0.0]
        error12 = 0.0
        err_reliable1 = [0]
        err_reliable2 = [0]
        retrieve(workspace, (a_i, 0), (b_i, 0), (r_i, 0), (e_i, 0))
        a1 = a_i[0]
        b1 = 0.5 * (a_i[0] + b_i[0])
        a2 = b1
        b2 = b_i[0]
        if c > a1 and c <= b1:
            b1 = 0.5 * (c + b2)
            a2 = b1
        elif c > b1 and c < b2:
            b1 = 0.5 * (a1 + c)
            a2 = b1
        qc25c(f, a1, b1, c, (area1, 0), (error1, 0), (err_reliable1, 0))
        qc25c(f, a2, b2, c, (area2, 0), (error2, 0), (err_reliable2, 0))
        area12 = area1[0] + area2[0]
        error12 = error1[0] + error2[0]
        errsum += error12 - e_i[0]
        area += area12 - r_i[0]
        if err_reliable1[0] and err_reliable2[0]:
            delta = r_i[0] - area12
            if abs(delta) <= 1e-05 * abs(area12) and error12 >= 0.99 * e_i[0]:
                roundoff_type1 += 1
            if iteration >= 10 and error12 > e_i[0]:
                roundoff_type2 += 1
        tolerance = epsabs if epsabs > epsrel * abs(area) else epsrel * abs(area)
        if errsum > tolerance:
            if roundoff_type1 >= 6 or roundoff_type2 >= 20:
                error_type = 2
            if subinterval_too_small(a1, a2, b2):
                error_type = 3
        update(workspace, a1, b1, area1[0], error1[0], a2, b2, area2[0], error2[0])
        retrieve(workspace, (a_i, 0), (b_i, 0), (r_i, 0), (e_i, 0))
        iteration += 1
        if not ((iteration < limit and (not error_type)) and errsum > tolerance):
            break
    result[0][result[1]] = sign * sum_results(workspace)
    abserr[0][abserr[1]] = errsum
    if errsum <= tolerance:
        return 0
    elif error_type == 2:
        gsl_error('roundoff error prevents tolerance from being achieved', 18)
        return 18
    elif error_type == 3:
        gsl_error('bad integrand behavior found in the integration interval', 21)
        return 21
    elif iteration == limit:
        gsl_error('maximum number of subdivisions reached', 11)
        return 11
    else:
        gsl_error('could not integrate function', 5)
        return 5
from .._err import gsl_error
from ..integration.qcheb import gsl_integration_qcheb
from ..integration.qk15 import gsl_integration_qk15
