"""Translated from integration/qawo.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cos, _fdiv, _i32, _ps, _sin
from .._types import gsl_function_struct

class extrapolation_table(_Struct):
    __slots__ = ('n', 'rlist2', 'nres', 'res3la')

    def __init__(self, n=0, rlist2=None, nres=0, res3la=None):
        self.n = n
        self.rlist2 = [0.0] * 52 if rlist2 is None else rlist2
        self.nres = nres
        self.res3la = [0.0] * 3 if res3la is None else res3la

    def copy(self):
        return extrapolation_table(self.n, list(self.rlist2), self.nres, list(self.res3la))

class fn_fourier_params(_Struct):
    __slots__ = ('function', 'omega')

    def __init__(self, function=None, omega=0.0):
        self.function = function
        self.omega = omega

    def copy(self):
        return fn_fourier_params(self.function, self.omega)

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

def reset_nrmax(workspace):
    workspace.nrmax = 0
    workspace.i = workspace.order[0][workspace.order[1]]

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

def increase_nrmax(workspace):
    id_ = workspace.nrmax
    level = workspace.level
    level_b, level_o = level or _N
    order = workspace.order
    order_b, order_o = order or _N
    limit = workspace.limit
    last = workspace.size - 1 & 18446744073709551615
    if last > 1 + limit // 2:
        jupbnd = _i32(limit + 1 - last)
    else:
        jupbnd = last
    for k in range(id_, jupbnd + 1):
        i_max = order_b[order_o + workspace.nrmax]
        workspace.i = i_max
        if level_b[level_o + i_max] < workspace.maximum_level:
            return 1
        workspace.nrmax += 1
    return 0

def large_interval(workspace):
    i = workspace.i
    level = workspace.level
    if level[0][level[1] + i] < workspace.maximum_level:
        return 1
    else:
        return 0

def initialise_table(table):
    table.n = 0
    table.nres = 0

def append_table(table, y):
    n = table.n
    table.rlist2[n] = y
    table.n += 1

def qelg(table, result, abserr):
    epstab = (table.rlist2, 0)
    epstab_b, epstab_o = epstab or _N
    res3la = (table.res3la, 0)
    res3la_b, res3la_o = res3la or _N
    n = table.n - 1 & 18446744073709551615
    current = epstab_b[epstab_o + n]
    absolute = 1.7976931348623157e+308
    relative = 1.1102230246251565e-15 * abs(current)
    newelm = n // 2
    n_orig = n
    n_final = n
    nres_orig = table.nres
    result[0][result[1]] = current
    abserr[0][abserr[1]] = 1.7976931348623157e+308
    if n < 2:
        result[0][result[1]] = current
        abserr[0][abserr[1]] = absolute if absolute > relative else relative
        return
    epstab_b[epstab_o + (n + 2)] = epstab_b[epstab_o + n]
    epstab_b[epstab_o + n] = 1.7976931348623157e+308
    for i in range(newelm):
        res = epstab_b[epstab_o + (n - 2 * i + 2)]
        e0 = epstab_b[epstab_o + (n - 2 * i - 2)]
        e1 = epstab_b[epstab_o + (n - 2 * i - 1)]
        e2 = res
        e1abs = abs(e1)
        delta2 = e2 - e1
        err2 = abs(delta2)
        tol2 = (abs(e2) if abs(e2) > e1abs else e1abs) * 2.220446049250313e-16
        delta3 = e1 - e0
        err3 = abs(delta3)
        tol3 = (e1abs if e1abs > abs(e0) else abs(e0)) * 2.220446049250313e-16
        if err2 <= tol2 and err3 <= tol3:
            result[0][result[1]] = res
            absolute = err2 + err3
            relative = 1.1102230246251565e-15 * abs(res)
            abserr[0][abserr[1]] = absolute if absolute > relative else relative
            return
        e3 = epstab_b[epstab_o + (n - 2 * i)]
        epstab_b[epstab_o + (n - 2 * i)] = e1
        delta1 = e1 - e3
        err1 = abs(delta1)
        tol1 = (e1abs if e1abs > abs(e3) else abs(e3)) * 2.220446049250313e-16
        if (err1 <= tol1 or err2 <= tol2) or err3 <= tol3:
            n_final = 2 * i
            break
        ss = (1.0 / delta1 if delta1 else _fdiv(1.0, delta1)) + (1.0 / delta2 if delta2 else _fdiv(1.0, delta2)) - (1.0 / delta3 if delta3 else _fdiv(1.0, delta3))
        if abs(ss * e1) <= 0.0001:
            n_final = 2 * i
            break
        res = e1 + (1.0 / ss if ss else _fdiv(1.0, ss))
        epstab_b[epstab_o + (n - 2 * i)] = res
        error = err2 + abs(res - e2) + err3
        if error <= abserr[0][abserr[1]]:
            abserr[0][abserr[1]] = error
            result[0][result[1]] = res
    limexp = 49
    if n_final == limexp:
        n_final = 2 * (limexp // 2)
    if n_orig % 2 == 1:
        for i in range(newelm + 1):
            epstab_b[epstab_o + (1 + i * 2)] = epstab_b[epstab_o + (i * 2 + 3)]
    else:
        for i in range(newelm + 1):
            epstab_b[epstab_o + i * 2] = epstab_b[epstab_o + (i * 2 + 2)]
    if n_orig != n_final:
        for i in range(n_final + 1):
            epstab_b[epstab_o + i] = epstab_b[epstab_o + (n_orig - n_final + i)]
    table.n = n_final + 1
    if nres_orig < 3:
        res3la_b[res3la_o + nres_orig] = result[0][result[1]]
        abserr[0][abserr[1]] = 1.7976931348623157e+308
    else:
        abserr[0][abserr[1]] = abs(result[0][result[1]] - res3la_b[res3la_o + 2]) + abs(result[0][result[1]] - res3la_b[res3la_o + 1]) + abs(result[0][result[1]] - res3la_b[res3la_o])
        res3la_b[res3la_o] = res3la_b[res3la_o + 1]
        res3la_b[res3la_o + 1] = res3la_b[res3la_o + 2]
        res3la_b[res3la_o + 2] = result[0][result[1]]
    table.nres = nres_orig + 1
    abserr[0][abserr[1]] = abserr[0][abserr[1]] if abserr[0][abserr[1]] > 1.1102230246251565e-15 * abs(result[0][result[1]]) else 1.1102230246251565e-15 * abs(result[0][result[1]])
    return

def test_positivity(result, resabs):
    status = abs(result) >= 0.9999999999999889 * resabs
    return status

def qc25f(f, a, b, wf, level, result, abserr, resabs, resasc):
    center = 0.5 * (a + b)
    half_length = 0.5 * (b - a)
    omega = wf.omega
    par = omega * half_length
    if abs(par) < 2.0:
        weighted_function = gsl_function_struct()
        fn_params = fn_fourier_params()
        fn_params.function = f
        fn_params.omega = omega
        if wf.sine == 1:
            weighted_function.function = fn_sin
        else:
            weighted_function.function = fn_cos
        weighted_function.params = fn_params
        gsl_integration_qk15(weighted_function, a, b, result, abserr, resabs, resasc)
        return
    else:
        cheb12 = [0.0] * 13
        cheb24 = [0.0] * 25
        gsl_integration_qcheb(f, a, b, (cheb12, 0), (cheb24, 0))
        if level >= wf.n:
            gsl_error('table overflow in internal function', 7)
            return
        moment = (wf.chebmo[0], wf.chebmo[1] + 25 * level)
        res12_cos = cheb12[12] * moment[0][moment[1] + 12]
        res12_sin = 0.0
        for i in range(6):
            k = 10 - 2 * i & 18446744073709551615
            res12_cos += cheb12[k] * moment[0][moment[1] + k]
            res12_sin += cheb12[k + 1] * moment[0][moment[1] + (k + 1)]
        res24_cos = cheb24[24] * moment[0][moment[1] + 24]
        res24_sin = 0.0
        result_abs = abs(cheb24[24])
        for i in range(12):
            k = 22 - 2 * i & 18446744073709551615
            res24_cos += cheb24[k] * moment[0][moment[1] + k]
            res24_sin += cheb24[k + 1] * moment[0][moment[1] + (k + 1)]
            result_abs += abs(cheb24[k]) + abs(cheb24[k + 1])
        est_cos = abs(res24_cos - res12_cos)
        est_sin = abs(res24_sin - res12_sin)
        c = half_length * _cos(center * omega)
        s = half_length * _sin(center * omega)
        if wf.sine == 1:
            result[0][result[1]] = c * res24_sin + s * res24_cos
            abserr[0][abserr[1]] = abs(c * est_sin) + abs(s * est_cos)
        else:
            result[0][result[1]] = c * res24_cos - s * res24_sin
            abserr[0][abserr[1]] = abs(c * est_cos) + abs(s * est_sin)
        resabs[0][resabs[1]] = result_abs * half_length
        resasc[0][resasc[1]] = 1.7976931348623157e+308
        return

def fn_sin(x, params):
    p = _ps(params, fn_fourier_params)
    f = p.function
    w = p.omega
    wx = w * x
    sinwx = _sin(wx)
    return f.function(x, f.params) * sinwx

def fn_cos(x, params):
    p = _ps(params, fn_fourier_params)
    f = p.function
    w = p.omega
    wx = w * x
    coswx = _cos(wx)
    return f.function(x, f.params) * coswx

class _Goto_compute_result(Exception):
    pass

class _Goto_label70(Exception):
    pass

class _Goto_return_error(Exception):
    pass

def gsl_integration_qawo(f, a, epsabs, epsrel, limit, workspace, wf, result, abserr):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                result0 = [0.0]
                abserr0 = [0.0]
                resabs0 = [0.0]
                resasc0 = [0.0]
                ertest = 0.0
                error_over_large_intervals = 0.0
                reseps = [0.0]
                abseps = [0.0]
                correc = 0.0
                ktmin = 0
                roundoff_type1 = 0
                roundoff_type2 = 0
                roundoff_type3 = 0
                error_type = 0
                error_type2 = 0
                iteration = 0
                positive_integrand = 0
                extrapolate = 0
                extall = 0
                disallow_extrapolation = 0
                table = extrapolation_table()
                b = a + wf.L
                abs_omega = abs(wf.omega)
                initialise(workspace, a, b)
                result[0][result[1]] = 0.0
                abserr[0][abserr[1]] = 0.0
                if limit > workspace.limit:
                    gsl_error('iteration limit exceeds available workspace', 4)
                    return 4
                if epsabs <= 0.0 and (epsrel < 1.1102230246251565e-14 or epsrel < 5e-29):
                    gsl_error('tolerance cannot be achieved with given epsabs and epsrel', 13)
                    return 13
                qc25f(f, a, b, wf, 0, (result0, 0), (abserr0, 0), (resabs0, 0), (resasc0, 0))
                set_initial_result(workspace, result0[0], abserr0[0])
                tolerance = epsabs if epsabs > epsrel * abs(result0[0]) else epsrel * abs(result0[0])
                if abserr0[0] <= 2.220446049250313e-14 * resabs0[0] and abserr0[0] > tolerance:
                    result[0][result[1]] = result0[0]
                    abserr[0][abserr[1]] = abserr0[0]
                    gsl_error('cannot reach tolerance because of roundoff error on first attempt', 18)
                    return 18
                elif abserr0[0] <= tolerance and abserr0[0] != resasc0[0] or abserr0[0] == 0.0:
                    result[0][result[1]] = result0[0]
                    abserr[0][abserr[1]] = abserr0[0]
                    return 0
                elif limit == 1:
                    result[0][result[1]] = result0[0]
                    abserr[0][abserr[1]] = abserr0[0]
                    gsl_error('a maximum of one iteration was insufficient', 11)
                    return 11
                initialise_table(table)
                if 0.5 * abs_omega * abs(b - a) <= 2.0:
                    append_table(table, result0[0])
                    extall = 1
                area = result0[0]
                errsum = abserr0[0]
                res_ext = result0[0]
                err_ext = 1.7976931348623157e+308
                positive_integrand = test_positivity(result0[0], resabs0[0])
                iteration = 1
                while True:
                    _pc2c = False
                    _pc2b = False
                    _pc2 = 0
                    while True:
                        try:
                            if _pc2 == 0:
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
                                resasc1 = [0.0]
                                resasc2 = [0.0]
                                resabs1 = [0.0]
                                resabs2 = [0.0]
                                retrieve(workspace, (a_i, 0), (b_i, 0), (r_i, 0), (e_i, 0))
                                current_level = workspace.level[0][workspace.level[1] + workspace.i] + 1
                                if current_level >= wf.n:
                                    error_type = -1
                                    _pc2b = True
                                    break
                                a1 = a_i[0]
                                b1 = 0.5 * (a_i[0] + b_i[0])
                                a2 = b1
                                b2 = b_i[0]
                                iteration += 1
                                qc25f(f, a1, b1, wf, current_level, (area1, 0), (error1, 0), (resabs1, 0), (resasc1, 0))
                                qc25f(f, a2, b2, wf, current_level, (area2, 0), (error2, 0), (resabs2, 0), (resasc2, 0))
                                area12 = area1[0] + area2[0]
                                error12 = error1[0] + error2[0]
                                last_e_i = e_i[0]
                                errsum = errsum + error12 - e_i[0]
                                area = area + area12 - r_i[0]
                                tolerance = epsabs if epsabs > epsrel * abs(area) else epsrel * abs(area)
                                if resasc1[0] != error1[0] and resasc2[0] != error2[0]:
                                    delta = r_i[0] - area12
                                    if abs(delta) <= 1e-05 * abs(area12) and error12 >= 0.99 * e_i[0]:
                                        if not extrapolate:
                                            roundoff_type1 += 1
                                        else:
                                            roundoff_type2 += 1
                                    if iteration > 10 and error12 > e_i[0]:
                                        roundoff_type3 += 1
                                if roundoff_type1 + roundoff_type2 >= 10 or roundoff_type3 >= 20:
                                    error_type = 2
                                if roundoff_type2 >= 5:
                                    error_type2 = 1
                                if subinterval_too_small(a1, a2, b2):
                                    error_type = 4
                                update(workspace, a1, b1, area1[0], error1[0], a2, b2, area2[0], error2[0])
                                if errsum <= tolerance:
                                    raise _Goto_compute_result
                                if error_type:
                                    _pc2b = True
                                    break
                                if iteration >= limit - 1 & 18446744073709551615:
                                    error_type = 1
                                    _pc2b = True
                                    break
                                if iteration == 2 and extall:
                                    error_over_large_intervals = errsum
                                    ertest = tolerance
                                    append_table(table, area)
                                    _pc2c = True
                                    break
                                if disallow_extrapolation:
                                    _pc2c = True
                                    break
                                if extall:
                                    error_over_large_intervals += -last_e_i
                                    if current_level < workspace.maximum_level:
                                        error_over_large_intervals += error12
                                    if extrapolate:
                                        raise _Goto_label70
                                if large_interval(workspace):
                                    _pc2c = True
                                    break
                                if extall:
                                    extrapolate = 1
                                    workspace.nrmax = 1
                                else:
                                    i = workspace.i
                                    width = workspace.blist[0][workspace.blist[1] + i] - workspace.alist[0][workspace.alist[1] + i]
                                    if 0.25 * abs(width) * abs_omega > 2.0:
                                        _pc2c = True
                                        break
                                    extall = 1
                                    error_over_large_intervals = errsum
                                    ertest = tolerance
                                    _pc2c = True
                                    break
                            if _pc2 <= 1:
                                if not error_type2 and error_over_large_intervals > ertest:
                                    if increase_nrmax(workspace):
                                        _pc2c = True
                                        break
                                append_table(table, area)
                                if table.n < 3:
                                    reset_nrmax(workspace)
                                    extrapolate = 0
                                    error_over_large_intervals = errsum
                                    _pc2c = True
                                    break
                                qelg(table, (reseps, 0), (abseps, 0))
                                ktmin += 1
                                if ktmin > 5 and err_ext < 0.001 * errsum:
                                    error_type = 5
                                if abseps[0] < err_ext:
                                    ktmin = 0
                                    err_ext = abseps[0]
                                    res_ext = reseps[0]
                                    correc = error_over_large_intervals
                                    ertest = epsabs if epsabs > epsrel * abs(reseps[0]) else epsrel * abs(reseps[0])
                                    if err_ext <= ertest:
                                        _pc2b = True
                                        break
                                if table.n == 1:
                                    disallow_extrapolation = 1
                                if error_type == 5:
                                    _pc2b = True
                                    break
                                reset_nrmax(workspace)
                                extrapolate = 0
                                error_over_large_intervals = errsum
                            break
                        except _Goto_label70:
                            _pc2 = 1
                    if _pc2b:
                        break
                    if _pc2c:
                        if not iteration < limit:
                            break
                        continue
                    if not iteration < limit:
                        break
                result[0][result[1]] = res_ext
                abserr[0][abserr[1]] = err_ext
                if err_ext == 1.7976931348623157e+308:
                    raise _Goto_compute_result
                if error_type or error_type2:
                    if error_type2:
                        err_ext += correc
                    if error_type == 0:
                        error_type = 3
                    if res_ext != 0.0 and area != 0.0:
                        if _fdiv(err_ext, abs(res_ext)) > _fdiv(errsum, abs(area)):
                            raise _Goto_compute_result
                    elif err_ext > errsum:
                        raise _Goto_compute_result
                    elif area == 0.0:
                        raise _Goto_return_error
                max_area = abs(res_ext) if abs(res_ext) > abs(area) else abs(area)
                if not positive_integrand and max_area < 0.01 * resabs0[0]:
                    raise _Goto_return_error
                ratio = res_ext / area if area else _fdiv(res_ext, area)
                if (ratio < 0.01 or ratio > 100.0) or errsum > abs(area):
                    error_type = 6
                raise _Goto_return_error
            if _pc1 <= 1:
                result[0][result[1]] = sum_results(workspace)
                abserr[0][abserr[1]] = errsum
            if _pc1 <= 2:
                if error_type > 2:
                    error_type -= 1
                if error_type == 0:
                    return 0
                elif error_type == 1:
                    gsl_error('number of iterations was insufficient', 11)
                    return 11
                elif error_type == 2:
                    gsl_error('cannot reach tolerance because of roundoff error', 18)
                    return 18
                elif error_type == 3:
                    gsl_error('bad integrand behavior found in the integration interval', 21)
                    return 21
                elif error_type == 4:
                    gsl_error('roundoff error detected in extrapolation table', 18)
                    return 18
                elif error_type == 5:
                    gsl_error('integral is divergent, or slowly convergent', 22)
                    return 22
                elif error_type == -1:
                    gsl_error('exceeded limit of trigonometric table', 26)
                    return 26
                else:
                    gsl_error('could not integrate function', 5)
                    return 5
            break
        except _Goto_compute_result:
            _pc1 = 1
        except _Goto_return_error:
            _pc1 = 2
from .._err import gsl_error
from ..integration.qcheb import gsl_integration_qcheb
from ..integration.qk15 import gsl_integration_qk15
