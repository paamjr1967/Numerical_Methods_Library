"""Translated from integration/qaws.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _i32, _log, _pow, _ps
from .._types import gsl_function_struct

class fn_qaws_params(_Struct):
    __slots__ = ('function', 'a', 'b', 'table')

    def __init__(self, function=None, a=0.0, b=0.0, table=None):
        self.function = function
        self.a = a
        self.b = b
        self.table = table

    def copy(self):
        return fn_qaws_params(self.function, self.a, self.b, self.table)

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

def append_interval(workspace, a1, b1, area1, error1):
    i_new = workspace.size
    workspace.alist[0][workspace.alist[1] + i_new] = a1
    workspace.blist[0][workspace.blist[1] + i_new] = b1
    workspace.rlist[0][workspace.rlist[1] + i_new] = area1
    workspace.elist[0][workspace.elist[1] + i_new] = error1
    workspace.order[0][workspace.order[1] + i_new] = i_new
    workspace.level[0][workspace.level[1] + i_new] = 0
    workspace.size += 1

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

def qc25s(f, a, b, a1, b1, t, result, abserr, err_reliable):
    weighted_function = gsl_function_struct()
    fn_params = fn_qaws_params()
    fn_params.function = f
    fn_params.a = a
    fn_params.b = b
    fn_params.table = t
    weighted_function.params = fn_params
    if a1 == a and (t.alpha != 0.0 or t.mu != 0):
        cheb12 = [0.0] * 13
        cheb24 = [0.0] * 25
        factor = _pow(0.5 * (b1 - a1), t.alpha + 1.0)
        weighted_function.function = fn_qaws_R
        gsl_integration_qcheb(weighted_function, a1, b1, (cheb12, 0), (cheb24, 0))
        if t.mu == 0:
            res12 = [0.0]
            res24 = [0.0]
            u = factor
            compute_result((t.ri, 0), (cheb12, 0), (cheb24, 0), (res12, 0), (res24, 0))
            result[0][result[1]] = u * res24[0]
            abserr[0][abserr[1]] = abs(u * (res24[0] - res12[0]))
        else:
            res12a = [0.0]
            res24a = [0.0]
            res12b = [0.0]
            res24b = [0.0]
            u = factor * _log(b1 - a1)
            v = factor
            compute_result((t.ri, 0), (cheb12, 0), (cheb24, 0), (res12a, 0), (res24a, 0))
            compute_result((t.rg, 0), (cheb12, 0), (cheb24, 0), (res12b, 0), (res24b, 0))
            result[0][result[1]] = u * res24a[0] + v * res24b[0]
            abserr[0][abserr[1]] = abs(u * (res24a[0] - res12a[0])) + abs(v * (res24b[0] - res12b[0]))
        err_reliable[0][err_reliable[1]] = 0
        return
    elif b1 == b and (t.beta != 0.0 or t.nu != 0):
        cheb12 = [0.0] * 13
        cheb24 = [0.0] * 25
        factor = _pow(0.5 * (b1 - a1), t.beta + 1.0)
        weighted_function.function = fn_qaws_L
        gsl_integration_qcheb(weighted_function, a1, b1, (cheb12, 0), (cheb24, 0))
        if t.nu == 0:
            res12 = [0.0]
            res24 = [0.0]
            u = factor
            compute_result((t.rj, 0), (cheb12, 0), (cheb24, 0), (res12, 0), (res24, 0))
            result[0][result[1]] = u * res24[0]
            abserr[0][abserr[1]] = abs(u * (res24[0] - res12[0]))
        else:
            res12a = [0.0]
            res24a = [0.0]
            res12b = [0.0]
            res24b = [0.0]
            u = factor * _log(b1 - a1)
            v = factor
            compute_result((t.rj, 0), (cheb12, 0), (cheb24, 0), (res12a, 0), (res24a, 0))
            compute_result((t.rh, 0), (cheb12, 0), (cheb24, 0), (res12b, 0), (res24b, 0))
            result[0][result[1]] = u * res24a[0] + v * res24b[0]
            abserr[0][abserr[1]] = abs(u * (res24a[0] - res12a[0])) + abs(v * (res24b[0] - res12b[0]))
        err_reliable[0][err_reliable[1]] = 0
        return
    else:
        resabs = [0.0]
        resasc = [0.0]
        weighted_function.function = fn_qaws
        gsl_integration_qk15(weighted_function, a1, b1, result, abserr, (resabs, 0), (resasc, 0))
        if abserr[0][abserr[1]] == resasc[0]:
            err_reliable[0][err_reliable[1]] = 0
        else:
            err_reliable[0][err_reliable[1]] = 1
        return

def fn_qaws(x, params):
    p = _ps(params, fn_qaws_params)
    f = p.function
    t = p.table
    factor = 1.0
    if t.alpha != 0.0:
        factor *= _pow(x - p.a, t.alpha)
    if t.beta != 0.0:
        factor *= _pow(p.b - x, t.beta)
    if t.mu == 1:
        factor *= _log(x - p.a)
    if t.nu == 1:
        factor *= _log(p.b - x)
    return factor * f.function(x, f.params)

def fn_qaws_L(x, params):
    p = _ps(params, fn_qaws_params)
    f = p.function
    t = p.table
    factor = 1.0
    if t.alpha != 0.0:
        factor *= _pow(x - p.a, t.alpha)
    if t.mu == 1:
        factor *= _log(x - p.a)
    return factor * f.function(x, f.params)

def fn_qaws_R(x, params):
    p = _ps(params, fn_qaws_params)
    f = p.function
    t = p.table
    factor = 1.0
    if t.beta != 0.0:
        factor *= _pow(p.b - x, t.beta)
    if t.nu == 1:
        factor *= _log(p.b - x)
    return factor * f.function(x, f.params)

def compute_result(r, cheb12, cheb24, result12, result24):
    r_b, r_o = r or _N
    cheb12_b, cheb12_o = cheb12 or _N
    cheb24_b, cheb24_o = cheb24 or _N
    res12 = 0.0
    res24 = 0.0
    for i in range(13):
        res12 += r_b[r_o + i] * cheb12_b[cheb12_o + i]
    for i in range(25):
        res24 += r_b[r_o + i] * cheb24_b[cheb24_o + i]
    result12[0][result12[1]] = res12
    result24[0][result24[1]] = res24

def gsl_integration_qaws(f, a, b, t, epsabs, epsrel, limit, workspace, result, abserr):
    iteration = 0
    roundoff_type1 = 0
    roundoff_type2 = 0
    error_type = 0
    initialise(workspace, a, b)
    result[0][result[1]] = 0.0
    abserr[0][abserr[1]] = 0.0
    if limit > workspace.limit:
        gsl_error('iteration limit exceeds available workspace', 4)
        return 4
    if b <= a:
        gsl_error('limits must form an ascending sequence, a < b', 4)
        return 4
    if epsabs <= 0.0 and (epsrel < 1.1102230246251565e-14 or epsrel < 5e-29):
        gsl_error('tolerance cannot be achieved with given epsabs and epsrel', 13)
        return 13
    area1 = [0.0]
    area2 = [0.0]
    error1 = [0.0]
    error2 = [0.0]
    err_reliable1 = [0]
    err_reliable2 = [0]
    a1 = a
    b1 = 0.5 * (a + b)
    a2 = b1
    b2 = b
    qc25s(f, a, b, a1, b1, t, (area1, 0), (error1, 0), (err_reliable1, 0))
    qc25s(f, a, b, a2, b2, t, (area2, 0), (error2, 0), (err_reliable2, 0))
    if error1[0] > error2[0]:
        append_interval(workspace, a1, b1, area1[0], error1[0])
        append_interval(workspace, a2, b2, area2[0], error2[0])
    else:
        append_interval(workspace, a2, b2, area2[0], error2[0])
        append_interval(workspace, a1, b1, area1[0], error1[0])
    result0 = area1[0] + area2[0]
    abserr0 = error1[0] + error2[0]
    tolerance = epsabs if epsabs > epsrel * abs(result0) else epsrel * abs(result0)
    if abserr0 < tolerance and abserr0 < 0.01 * abs(result0):
        result[0][result[1]] = result0
        abserr[0][abserr[1]] = abserr0
        return 0
    elif limit == 1:
        result[0][result[1]] = result0
        abserr[0][abserr[1]] = abserr0
        gsl_error('a maximum of one iteration was insufficient', 11)
        return 11
    area = result0
    errsum = abserr0
    iteration = 2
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
        qc25s(f, a, b, a1, b1, t, (area1, 0), (error1, 0), (err_reliable1, 0))
        qc25s(f, a, b, a2, b2, t, (area2, 0), (error2, 0), (err_reliable2, 0))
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
    result[0][result[1]] = sum_results(workspace)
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
