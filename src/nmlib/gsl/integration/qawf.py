"""Translated from integration/qawf.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _floor

class extrapolation_table(_Struct):
    __slots__ = ('n', 'rlist2', 'nres', 'res3la')

    def __init__(self, n=0, rlist2=None, nres=0, res3la=None):
        self.n = n
        self.rlist2 = [0.0] * 52 if rlist2 is None else rlist2
        self.nres = nres
        self.res3la = [0.0] * 3 if res3la is None else res3la

    def copy(self):
        return extrapolation_table(self.n, list(self.rlist2), self.nres, list(self.res3la))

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

class _Goto_compute_result(Exception):
    pass

class _Goto_return_error(Exception):
    pass

def gsl_integration_qawf(f, a, epsabs, limit, workspace, cycle_workspace, wf, result, abserr):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                total_error = 0.0
                ktmin = 0
                iteration = 0
                table = extrapolation_table()
                omega = wf.omega
                p = 0.9
                factor = 1.0
                error_type = 0
                initialise(workspace, a, a)
                result[0][result[1]] = 0.0
                abserr[0][abserr[1]] = 0.0
                if limit > workspace.limit:
                    gsl_error('iteration limit exceeds available workspace', 4)
                    return 4
                if epsabs <= 0.0:
                    gsl_error('absolute tolerance epsabs must be positive', 13)
                    return 13
                if omega == 0.0:
                    if wf.sine == 1:
                        result[0][result[1]] = 0.0
                        abserr[0][abserr[1]] = 0.0
                        return 0
                    else:
                        status = gsl_integration_qagiu(f, a, epsabs, 0.0, cycle_workspace.limit, cycle_workspace, result, abserr)
                        return status
                if epsabs > _fdiv(2.2250738585072014e-308, 1.0 - p):
                    eps = epsabs * (1.0 - p)
                else:
                    eps = epsabs
                initial_eps = eps
                area = 0.0
                errsum = 0.0
                res_ext = 0.0
                err_ext = 1.7976931348623157e+308
                correc = 0.0
                cycle = _fdiv((2.0 * _floor(abs(omega)) + 1.0) * 3.141592653589793, abs(omega))
                gsl_integration_qawo_table_set_length(wf, cycle)
                initialise_table(table)
                for iteration in range(limit):
                    area1 = [0.0]
                    error1 = [0.0]
                    reseps = [0.0]
                    erreps = [0.0]
                    a1 = a + iteration * cycle
                    b1 = a1 + cycle
                    epsabs1 = eps * factor
                    status = gsl_integration_qawo(f, a1, epsabs1, 0.0, limit, cycle_workspace, wf, (area1, 0), (error1, 0))
                    append_interval(workspace, a1, b1, area1[0], error1[0])
                    factor *= p
                    area = area + area1[0]
                    errsum = errsum + error1[0]
                    truncation_error = 50.0 * abs(area1[0])
                    total_error = errsum + truncation_error
                    if total_error < epsabs and iteration > 4:
                        raise _Goto_compute_result
                    if error1[0] > correc:
                        correc = error1[0]
                    if status:
                        eps = initial_eps if initial_eps > correc * (1.0 - p) else correc * (1.0 - p)
                    if (status and total_error < 10.0 * correc) and iteration > 3:
                        raise _Goto_compute_result
                    append_table(table, area)
                    if table.n < 2:
                        continue
                    qelg(table, (reseps, 0), (erreps, 0))
                    ktmin += 1
                    if ktmin >= 15 and err_ext < 0.001 * total_error:
                        error_type = 4
                    if erreps[0] < err_ext:
                        ktmin = 0
                        err_ext = erreps[0]
                        res_ext = reseps[0]
                        if err_ext + 10.0 * correc <= epsabs:
                            break
                        if err_ext <= epsabs and 10.0 * correc >= epsabs:
                            break
                else:
                    iteration = max(0, limit)
                if iteration == limit:
                    error_type = 1
                if err_ext == 1.7976931348623157e+308:
                    raise _Goto_compute_result
                err_ext = err_ext + 10.0 * correc
                result[0][result[1]] = res_ext
                abserr[0][abserr[1]] = err_ext
                if error_type == 0:
                    return 0
                if res_ext != 0.0 and area != 0.0:
                    if _fdiv(err_ext, abs(res_ext)) > _fdiv(errsum, abs(area)):
                        raise _Goto_compute_result
                elif err_ext > errsum:
                    raise _Goto_compute_result
                elif area == 0.0:
                    raise _Goto_return_error
                if error_type == 4:
                    err_ext = err_ext + truncation_error
                raise _Goto_return_error
            if _pc1 <= 1:
                result[0][result[1]] = area
                abserr[0][abserr[1]] = total_error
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
                    gsl_error('roundoff error detected in the extrapolation table', 18)
                    return 18
                elif error_type == 5:
                    gsl_error('integral is divergent, or slowly convergent', 22)
                    return 22
                else:
                    gsl_error('could not integrate function', 5)
                    return 5
            break
        except _Goto_compute_result:
            _pc1 = 1
        except _Goto_return_error:
            _pc1 = 2
from .._err import gsl_error
from ..integration.qags import gsl_integration_qagiu
from ..integration.qawo import gsl_integration_qawo
from ..integration.qmomof import gsl_integration_qawo_table_set_length
