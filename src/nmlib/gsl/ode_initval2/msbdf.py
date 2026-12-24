"""Translated from ode-initval2/msbdf.c of the GNU Scientific Library 2.9.
Copyright (C) 2009, 2010 Tuomo Keskitalo
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _N, _Struct, _cpy, _fdiv, _fill, _i32, _nan, _pow, _printf, _ps, _sqrt
from .._types import gsl_odeiv2_step_type

class msbdf_state_t(_Struct):
    __slots__ = ('z', 'zbackup', 'ytmp', 'ytmp2', 'l', 'hprev', 'hprevbackup', 'ordprev', 'ordprevbackup', 'errlev', 'abscor', 'abscorscaled', 'relcor', 'svec', 'tempvec', 'driver', 'dfdy', 'dfdt', 'M', 'p', 'rhs', 'ni', 'ord', 'tprev', 'ordwait', 'ordwaitbackup', 'failord', 'failt', 'ordp1coeffprev', 'nJ', 'nM', 'gammaprev', 'gammaprevbackup', 'failcount')

    def __init__(self, z=None, zbackup=None, ytmp=None, ytmp2=None, l=None, hprev=None, hprevbackup=None, ordprev=None, ordprevbackup=None, errlev=None, abscor=None, abscorscaled=None, relcor=None, svec=None, tempvec=None, driver=None, dfdy=None, dfdt=None, M=None, p=None, rhs=None, ni=0, ord=0, tprev=0.0, ordwait=0, ordwaitbackup=0, failord=0, failt=0.0, ordp1coeffprev=0.0, nJ=0, nM=0, gammaprev=0.0, gammaprevbackup=0.0, failcount=0):
        self.z = z
        self.zbackup = zbackup
        self.ytmp = ytmp
        self.ytmp2 = ytmp2
        self.l = l
        self.hprev = hprev
        self.hprevbackup = hprevbackup
        self.ordprev = ordprev
        self.ordprevbackup = ordprevbackup
        self.errlev = errlev
        self.abscor = abscor
        self.abscorscaled = abscorscaled
        self.relcor = relcor
        self.svec = svec
        self.tempvec = tempvec
        self.driver = driver
        self.dfdy = dfdy
        self.dfdt = dfdt
        self.M = M
        self.p = p
        self.rhs = rhs
        self.ni = ni
        self.ord = ord
        self.tprev = tprev
        self.ordwait = ordwait
        self.ordwaitbackup = ordwaitbackup
        self.failord = failord
        self.failt = failt
        self.ordp1coeffprev = ordp1coeffprev
        self.nJ = nJ
        self.nM = nM
        self.gammaprev = gammaprev
        self.gammaprevbackup = gammaprevbackup
        self.failcount = failcount

    def copy(self):
        return msbdf_state_t(self.z, self.zbackup, self.ytmp, self.ytmp2, self.l, self.hprev, self.hprevbackup, self.ordprev, self.ordprevbackup, self.errlev, self.abscor, self.abscorscaled, self.relcor, self.svec, self.tempvec, self.driver, self.dfdy, self.dfdt, self.M, self.p, self.rhs, self.ni, self.ord, self.tprev, self.ordwait, self.ordwaitbackup, self.failord, self.failt, self.ordp1coeffprev, self.nJ, self.nM, self.gammaprev, self.gammaprevbackup, self.failcount)

def msbdf_alloc(dim):
    state = msbdf_state_t()
    if state is None:
        gsl_error('failed to allocate space for msbdf_state', 8)
        return None
    state.z = ([0.0] * (6 * dim), 0)
    if state.z is None:
        gsl_error('failed to allocate space for z', 8)
        return None
    state.zbackup = ([0.0] * (6 * dim), 0)
    if state.zbackup is None:
        gsl_error('failed to allocate space for zbackup', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    state.ytmp2 = ([0.0] * dim, 0)
    if state.ytmp2 is None:
        gsl_error('failed to allocate space for ytmp2', 8)
        return None
    state.l = ([0.0] * 6, 0)
    if state.l is None:
        gsl_error('failed to allocate space for l', 8)
        return None
    state.hprev = ([0.0] * 5, 0)
    if state.hprev is None:
        gsl_error('failed to allocate space for hprev', 8)
        return None
    state.hprevbackup = ([0.0] * 5, 0)
    if state.hprevbackup is None:
        gsl_error('failed to allocate space for hprevbackup', 8)
        return None
    state.ordprev = ([0] * 5, 0)
    if state.ordprev is None:
        gsl_error('failed to allocate space for ordprev', 8)
        return None
    state.ordprevbackup = ([0] * 5, 0)
    if state.ordprevbackup is None:
        gsl_error('failed to allocate space for ordprevbackup', 8)
        return None
    state.errlev = ([0.0] * dim, 0)
    if state.errlev is None:
        gsl_error('failed to allocate space for errlev', 8)
        return None
    state.abscor = gsl_vector_alloc(dim)
    if state.abscor is None:
        gsl_error('failed to allocate space for abscor', 8)
        return None
    state.relcor = gsl_vector_alloc(dim)
    if state.relcor is None:
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for relcor', 8)
        return None
    state.svec = gsl_vector_alloc(dim)
    if state.svec is None:
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for svec', 8)
        return None
    state.tempvec = gsl_vector_alloc(dim)
    if state.tempvec is None:
        gsl_vector_free(state.svec)
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for tempvec', 8)
        return None
    state.dfdy = gsl_matrix_alloc(dim, dim)
    if state.dfdy is None:
        gsl_vector_free(state.tempvec)
        gsl_vector_free(state.svec)
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for dfdy', 8)
        return None
    state.dfdt = ([0.0] * dim, 0)
    if state.dfdt is None:
        gsl_matrix_free(state.dfdy)
        gsl_vector_free(state.tempvec)
        gsl_vector_free(state.svec)
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for dfdt', 8)
        return None
    state.M = gsl_matrix_alloc(dim, dim)
    if state.M is None:
        gsl_matrix_free(state.dfdy)
        gsl_vector_free(state.tempvec)
        gsl_vector_free(state.svec)
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for M', 8)
        return None
    state.p = gsl_permutation_alloc(dim)
    if state.p is None:
        gsl_matrix_free(state.M)
        gsl_matrix_free(state.dfdy)
        gsl_vector_free(state.tempvec)
        gsl_vector_free(state.svec)
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for p', 8)
        return None
    state.rhs = gsl_vector_alloc(dim)
    if state.rhs is None:
        gsl_permutation_free(state.p)
        gsl_matrix_free(state.M)
        gsl_matrix_free(state.dfdy)
        gsl_vector_free(state.tempvec)
        gsl_vector_free(state.svec)
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for rhs', 8)
        return None
    state.abscorscaled = gsl_vector_alloc(dim)
    if state.abscorscaled is None:
        gsl_vector_free(state.rhs)
        gsl_permutation_free(state.p)
        gsl_matrix_free(state.M)
        gsl_matrix_free(state.dfdy)
        gsl_vector_free(state.tempvec)
        gsl_vector_free(state.svec)
        gsl_vector_free(state.relcor)
        gsl_vector_free(state.abscor)
        gsl_error('failed to allocate space for abscorscaled', 8)
        return None
    msbdf_reset(state, dim)
    state.driver = None
    return state

def msbdf_failurehandler(vstate, dim, t):
    state = _ps(vstate, msbdf_state_t)
    ord = state.ord
    if ((ord > 1 and ord - state.ordprev[0][state.ordprev[1]] & 18446744073709551615 == 0) and ord == state.failord) and t == state.failt:
        state.ord = state.ord - 1 & 18446744073709551615
    state.failord = ord
    state.failt = t
    state.ni += 1
    if ord == 1:
        msbdf_reset(vstate, dim)
    return 0

def msbdf_calccoeffs(ord, ordwait, h, hprev, l, errcoeff, ordm1coeff, ordp1coeff, ordp2coeff, gamma):
    hprev_b, hprev_o = hprev or _N
    l_b, l_o = l or _N
    if ord == 1:
        l_b[l_o] = 1.0
        l_b[l_o + 1] = 1.0
        errcoeff[0][errcoeff[1]] = 0.5
        ordp1coeff[0][ordp1coeff[1]] = 2.0
        hsum = h + hprev_b[hprev_o]
        a5 = -1.5
        a6 = -1.0 - (h / hsum if hsum else _fdiv(h, hsum))
        c2 = _fdiv(2.0, 1.0 - a6 + a5)
        ordp2coeff[0][ordp2coeff[1]] = abs(c2 * (h / hsum if hsum else _fdiv(h, hsum)) * 3.0 * a5)
    else:
        hsum = h
        coeff1 = -1.0
        _fill(l, 6, 0.0)
        l_b[l_o] = 1.0
        l_b[l_o + 1] = 1.0
        for i in range(2, ord):
            hsum += hprev_b[hprev_o + (i - 2)]
            coeff1 += -1.0 / i if i else _fdiv(-1.0, i)
            for j in range(i, 0, -1):
                l_b[l_o + j] += (h / hsum if hsum else _fdiv(h, hsum)) * l_b[l_o + (j - 1)]
        coeff1 += -1.0 / ord if ord else _fdiv(-1.0, ord)
        x = -l_b[l_o + 1] - coeff1
        for i in range(ord, 0, -1):
            l_b[l_o + i] += l_b[l_o + (i - 1)] * x
        hsum += hprev_b[hprev_o + (ord - 2)]
        coeff2 = -l_b[l_o + 1] - (h / hsum if hsum else _fdiv(h, hsum))
        a1 = 1.0 - coeff2 + coeff1
        a2 = 1.0 + ord * a1
        errcoeff[0][errcoeff[1]] = abs(_fdiv(a1, coeff1 * a2))
        if ordwait < 2:
            a3 = coeff1 + (1.0 / ord if ord else _fdiv(1.0, ord))
            a4 = coeff2 + (h / hsum if hsum else _fdiv(h, hsum))
            c1 = _fdiv(a3, 1.0 - a4 + a3)
            ordm1coeff[0][ordm1coeff[1]] = abs(_fdiv(c1, _fdiv(x, l_b[l_o + ord])))
            ordp1coeff[0][ordp1coeff[1]] = abs(_fdiv(a2, l_b[l_o + ord] * (h / hsum if hsum else _fdiv(h, hsum)) / x if x else _fdiv(l_b[l_o + ord] * (h / hsum if hsum else _fdiv(h, hsum)), x)))
            hsum += hprev_b[hprev_o + (ord - 1)]
            a5 = coeff1 - _fdiv(1.0, ord + 1.0)
            a6 = coeff2 - (h / hsum if hsum else _fdiv(h, hsum))
            c2 = _fdiv(a2, 1.0 - a6 + a5)
            ordp2coeff[0][ordp2coeff[1]] = abs(c2 * (h / hsum if hsum else _fdiv(h, hsum)) * (ord + 2) * a5)
    gamma[0][gamma[1]] = _fdiv(h, l_b[l_o + 1])
    return 0

def msbdf_update(vstate, dim, dfdy, dfdt, t, y, sys, M, p, iter, nJ, nM, tprev, failt, gamma, gammaprev, hratio):
    c = 0.2
    gammarel = abs((gamma / gammaprev if gammaprev else _fdiv(gamma, gammaprev)) - 1.0)
    if (nJ[0][nJ[1]] == 0 or nJ[0][nJ[1]] > 50) or (t == failt and (gammarel < c or hratio < 1.0)):
        s = sys.jacobian(t, y, dfdy.data, dfdt, sys.params)
        if s == 9:
            return s
        if s != 0:
            msbdf_failurehandler(vstate, dim, t)
            return s
        nJ[0][nJ[1]] = 0
    if (((nM[0][nM[1]] == 0 or nM[0][nM[1]] > 20) or gammarel >= c) or t == tprev) or t == failt:
        gsl_matrix_memcpy(M, dfdy)
        gsl_matrix_scale(M, -gamma)
        for i in range(dim):
            gsl_matrix_set(M, i, i, M.data[0][M.data[1] + i * M.tda + i] + 1.0)
        signum = [0]
        s = gsl_linalg_LU_decomp(M, p, (signum, 0))
        if s != 0:
            return -1
        nM[0][nM[1]] = 0
    return 0

def msbdf_corrector(vstate, sys, t, h, dim, z, errlev, l, errcoeff, abscor, relcor, ytmp, ytmp2, dfdy, dfdt, M, p, rhs, nJ, nM, tprev, failt, gamma, gammaprev, hprev0):
    z_b, z_o = z or _N
    errlev_b, errlev_o = errlev or _N
    l_b, l_o = l or _N
    ytmp_b, ytmp_o = ytmp or _N
    ytmp2_b, ytmp2_o = ytmp2 or _N
    max_iter = 3
    convrate = 1.0
    stepnorm = 0.0
    stepnormprev = 0.0
    s = sys.function(t + h, z, ytmp, sys.params)
    if s == 9:
        return s
    if s != 0:
        msbdf_failurehandler(vstate, dim, t)
        return s
    gsl_vector_set_zero(abscor)
    for mi in range(max_iter):
        safety = 0.3
        safety2 = 0.1
        if mi == 0:
            s = msbdf_update(vstate, dim, dfdy, dfdt, t + h, z, sys, M, p, mi, nJ, nM, tprev, failt, gamma, gammaprev, h / hprev0 if hprev0 else _fdiv(h, hprev0))
            if s != 0:
                return s
        for i in range(dim):
            r = -1.0 * abscor.data[0][abscor.data[1] + i * abscor.stride] - _fdiv(z_b[z_o + (dim + i)], l_b[l_o + 1]) + gamma * ytmp_b[ytmp_o + i]
            gsl_vector_set(rhs, i, r)
        s = gsl_linalg_LU_solve(M, p, rhs, relcor)
        if s != 0:
            msbdf_failurehandler(vstate, dim, t)
            return -1
        for i in range(dim):
            r = abscor.data[0][abscor.data[1] + i * abscor.stride] + relcor.data[0][relcor.data[1] + i * relcor.stride]
            gsl_vector_set(abscor, i, r)
            ytmp2_b[ytmp2_o + i] = z_b[z_o + i] + r
            gsl_vector_set(relcor, i, _fdiv(relcor.data[0][relcor.data[1] + i * relcor.stride], errlev_b[errlev_o + i]))
        stepnorm = _fdiv(gsl_blas_dnrm2(relcor), _sqrt(float(dim)))
        if mi > 0:
            convrate = safety * convrate if safety * convrate > (stepnorm / stepnormprev if stepnormprev else _fdiv(stepnorm, stepnormprev)) else stepnorm / stepnormprev if stepnormprev else _fdiv(stepnorm, stepnormprev)
        else:
            convrate = 1.0
        convtest = (convrate if convrate < 1.0 else 1.0) * stepnorm * errcoeff / safety2 if safety2 else _fdiv((convrate if convrate < 1.0 else 1.0) * stepnorm * errcoeff, safety2)
        if convtest <= 1.0:
            break
        div_const = 2.0
        if mi > 1 and stepnorm > div_const * stepnormprev:
            msbdf_failurehandler(vstate, dim, t)
            return -1
        s = sys.function(t + h, ytmp2, ytmp, sys.params)
        if s == 9:
            return s
        if s != 0:
            msbdf_failurehandler(vstate, dim, t)
            return s
        stepnormprev = stepnorm
    else:
        mi = max(0, max_iter)
    if mi == max_iter:
        msbdf_failurehandler(vstate, dim, t)
        return -1
    return 0

def msbdf_eval_order(abscorscaled, tempvec, svec, errcoeff, dim, errlev, ordm1coeff, ordp1coeff, ordp1coeffprev, ordp2coeff, hprev, h, z, ord):
    errlev_b, errlev_o = errlev or _N
    z_b, z_o = z or _N
    ordest = 0.0
    ordm1est = 0.0
    ordp1est = 0.0
    safety = 1e-06
    bias = 6.0
    bias2 = 10.0
    min_incr = 1.5
    ordest = _fdiv(1.0, _pow(_fdiv(bias * gsl_blas_dnrm2(abscorscaled), _sqrt(float(dim))) * errcoeff, _fdiv(1.0, ord[0][ord[1]] + 1)) + safety)
    if ord[0][ord[1]] > 1:
        for i in range(dim):
            gsl_vector_set(tempvec, i, _fdiv(z_b[z_o + (ord[0][ord[1]] * dim + i)], errlev_b[errlev_o + i]))
        ordm1est = _fdiv(1.0, _pow(_fdiv(bias * gsl_blas_dnrm2(tempvec), _sqrt(float(dim))) / ordm1coeff if ordm1coeff else _fdiv(_fdiv(bias * gsl_blas_dnrm2(tempvec), _sqrt(float(dim))), ordm1coeff), _fdiv(1.0, ord[0][ord[1]])) + safety)
    else:
        ordm1est = 0.0
    if ord[0][ord[1]] < 5:
        c = (-ordp1coeff / ordp1coeffprev if ordp1coeffprev else _fdiv(-ordp1coeff, ordp1coeffprev)) * _pow(_fdiv(h, hprev[0][hprev[1] + 1]), float(ord[0][ord[1]] + 1))
        for i in range(dim):
            gsl_vector_set(svec, i, svec.data[0][svec.data[1] + i * svec.stride] * c + abscorscaled.data[0][abscorscaled.data[1] + i * abscorscaled.stride])
        ordp1est = _fdiv(1.0, _pow(_fdiv(bias2 * gsl_blas_dnrm2(svec), _sqrt(float(dim))) / ordp2coeff if ordp2coeff else _fdiv(_fdiv(bias2 * gsl_blas_dnrm2(svec), _sqrt(float(dim))), ordp2coeff), _fdiv(1.0, ord[0][ord[1]] + 2)) + safety)
    else:
        ordp1est = 0.0
    if (ordm1est > ordest and ordm1est > ordp1est) and ordm1est > min_incr:
        ord[0][ord[1]] = ord[0][ord[1]] - 1 & 18446744073709551615
    elif (ordp1est > ordest and ordp1est > ordm1est) and ordp1est > min_incr:
        ord[0][ord[1]] = ord[0][ord[1]] + 1
    return 0

def msbdf_check_no_order_decrease(ordprev):
    ordprev_b, ordprev_o = ordprev or _N
    for i in range(4):
        if ordprev_b[ordprev_o + (i + 1)] > ordprev_b[ordprev_o + i]:
            return 0
    return 1

def msbdf_check_step_size_decrease(hprev):
    hprev_b, hprev_o = hprev or _N
    max_ = abs(hprev_b[hprev_o])
    min_ = abs(hprev_b[hprev_o])
    decrease_limit = 0.5
    for i in range(1, 5):
        h = abs(hprev_b[hprev_o + i])
        if h > min_ and h > max_:
            max_ = h
    if (min_ / max_ if max_ else _fdiv(min_, max_)) < decrease_limit:
        return 1
    return 0

def msbdf_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    dydt_in_b, dydt_in_o = dydt_in or _N
    state = _ps(vstate, msbdf_state_t)
    z = state.z
    z_b, z_o = z or _N
    zbackup = state.zbackup
    ytmp = state.ytmp
    ytmp2 = state.ytmp2
    l = state.l
    l_b, l_o = l or _N
    hprev = state.hprev
    hprev_b, hprev_o = hprev or _N
    hprevbackup = state.hprevbackup
    ordprev = state.ordprev
    ordprev_b, ordprev_o = ordprev or _N
    ordprevbackup = state.ordprevbackup
    ordprevbackup_b, ordprevbackup_o = ordprevbackup or _N
    errlev = state.errlev
    errlev_b, errlev_o = errlev or _N
    abscor = state.abscor
    abscorscaled = state.abscorscaled
    relcor = state.relcor
    svec = state.svec
    tempvec = state.tempvec
    ord = state.ord
    ordm1coeff = [0.0]
    ordp1coeff = [0.0]
    ordp2coeff = [0.0]
    errcoeff = [0.0]
    gamma = [0.0]
    max_failcount = 3
    if state.ni > 0 and (t == state.tprev or t == state.failt):
        if state.ni == 1:
            msbdf_reset(vstate, dim)
        else:
            if ord > ordprev_b[ordprev_o]:
                state.ord = ordprev_b[ordprev_o]
                ord = state.ord
            _cpy(z, zbackup, 6 * dim)
            _cpy(hprev, hprevbackup, 5)
            for i in range(5):
                ordprev_b[ordprev_o + i] = ordprevbackup_b[ordprevbackup_o + i]
            state.ordwait = state.ordwaitbackup
            state.gammaprev = state.gammaprevbackup
        state.failcount += 1
        if state.failcount > max_failcount and state.ni > 1:
            msbdf_reset(vstate, dim)
            ord = state.ord
    else:
        _cpy(zbackup, z, 6 * dim)
        _cpy(hprevbackup, hprev, 5)
        for i in range(5):
            ordprevbackup_b[ordprevbackup_o + i] = ordprev_b[ordprev_o + i]
        state.ordwaitbackup = state.ordwait
        state.gammaprevbackup = state.gammaprev
        state.failcount = 0
    if state.driver is None:
        return 3
    else:
        for i_1 in range(dim):
            if dydt_in is not None:
                gsl_odeiv2_control_errlevel(state.driver.c, y_b[y_o + i_1], dydt_in_b[dydt_in_o + i_1], h, i_1, (errlev_b, errlev_o + i_1))
            else:
                gsl_odeiv2_control_errlevel(state.driver.c, y_b[y_o + i_1], 0.0, h, i_1, (errlev_b, errlev_o + i_1))
    if state.ni == 0:
        _fill(z, 6 * dim, 0.0)
        if dydt_in is not None:
            _cpy(ytmp, dydt_in, dim)
        else:
            s = sys.function(t, y, ytmp, sys.params)
            if s != 0:
                return s
        _cpy((z_b, z_o + 0 * dim), y, dim)
        _cpy((z_b, z_o + dim), ytmp, dim)
        for i_1 in range(dim):
            z_b[z_o + (dim + i_1)] *= h
    if ((ord > 1 and ord - ordprev_b[ordprev_o] & 18446744073709551615 == 0) and msbdf_check_no_order_decrease(ordprev)) and msbdf_check_step_size_decrease(hprev):
        state.ord = state.ord - 1 & 18446744073709551615
        state.ordwait = ord + 2
        ord = state.ord
    deltaord = _i32(ord - ordprev_b[ordprev_o])
    if deltaord > 1 or deltaord < -1:
        _printf('-- order change %d\n', deltaord)
        gsl_error('msbdf_apply too large order change', 7)
        return 7
    if deltaord == 1:
        if ord > 2:
            hsum = h
            coeff1 = -1.0
            coeff2 = 1.0
            hrelprev = 1.0
            hrelprod = 1.0
            hrel = 0.0
            _fill(l, 6, 0.0)
            l_b[l_o + 2] = 1.0
            for i_1 in range(1, ord - 1 & 18446744073709551615):
                hsum += hprev_b[hprev_o + i_1]
                hrel = hsum / h if h else _fdiv(hsum, h)
                hrelprod *= hrel
                coeff1 -= _fdiv(1.0, i_1 + 1)
                coeff2 += 1.0 / hrel if hrel else _fdiv(1.0, hrel)
                for j in range(i_1 + 2, 1, -1):
                    l_b[l_o + j] *= hrelprev
                    l_b[l_o + j] += l_b[l_o + (j - 1)]
                hrelprev = hrel
            c = (-coeff1 - coeff2) / hrelprod if hrelprod else _fdiv(-coeff1 - coeff2, hrelprod)
            for i_1 in range(dim):
                z_b[z_o + (ord * dim + i_1)] = c * abscor.data[0][abscor.data[1] + i_1 * abscor.stride]
            for i_1 in range(2, ord):
                for j in range(dim):
                    z_b[z_o + (i_1 * dim + j)] += l_b[l_o + i_1] * z_b[z_o + (ord * dim + j)]
        else:
            _fill((z_b, z_o + ord * dim), dim, 0.0)
    if deltaord == -1:
        hsum = 0.0
        _fill(l, 6, 0.0)
        l_b[l_o + 2] = 1.0
        for i_1 in range(1, ord):
            hsum += hprev_b[hprev_o + (i_1 - 1)]
            for j in range(i_1 + 2, 1, -1):
                l_b[l_o + j] *= hsum / h if h else _fdiv(hsum, h)
                l_b[l_o + j] += l_b[l_o + (j - 1)]
        for i_1 in range(2, ord + 1):
            for j in range(dim):
                z_b[z_o + (i_1 * dim + j)] += -l_b[l_o + i_1] * z_b[z_o + ((ord + 1) * dim + j)]
    if state.ni > 0 and h != hprev_b[hprev_o]:
        hrel = h / hprev_b[hprev_o] if hprev_b[hprev_o] else _fdiv(h, hprev_b[hprev_o])
        coeff = hrel
        for i_1 in range(1, ord + 1):
            for j in range(dim):
                z_b[z_o + (i_1 * dim + j)] *= coeff
            coeff *= hrel
    msbdf_calccoeffs(ord, state.ordwait, h, hprev, l, (errcoeff, 0), (ordm1coeff, 0), (ordp1coeff, 0), (ordp2coeff, 0), (gamma, 0))
    for i_1 in range(1, ord + 1):
        for j in range(ord, i_1 - 1 & 18446744073709551615, -1):
            for k in range(dim):
                z_b[z_o + ((j - 1) * dim + k)] += z_b[z_o + (j * dim + k)]
    s = msbdf_corrector(vstate, sys, t, h, dim, z, errlev, l, errcoeff[0], abscor, relcor, ytmp, ytmp2, state.dfdy, state.dfdt, state.M, state.p, state.rhs, (_Field(state, 'nJ'), 0), (_Field(state, 'nM'), 0), state.tprev, state.failt, gamma[0], state.gammaprev, hprev_b[hprev_o])
    if s != 0:
        return s
    for i_1 in range(ord + 1):
        for j in range(dim):
            z_b[z_o + (i_1 * dim + j)] += l_b[l_o + i_1] * abscor.data[0][abscor.data[1] + j * abscor.stride]
    if dydt_out is not None:
        s = sys.function(t + h, z, dydt_out, sys.params)
        if s == 9:
            return s
        if s != 0:
            msbdf_failurehandler(vstate, dim, t)
            return s
    for i_1 in range(dim):
        yerr_b[yerr_o + i_1] = abs(abscor.data[0][abscor.data[1] + i_1 * abscor.stride]) * errcoeff[0]
    for i_1 in range(dim):
        y_b[y_o + i_1] = z_b[z_o + (0 * dim + i_1)]
    for i_1 in range(dim):
        gsl_vector_set(abscorscaled, i_1, _fdiv(abscor.data[0][abscor.data[1] + i_1 * abscor.stride], errlev_b[errlev_o + i_1]))
    if state.ordwait == 1 and ord < 5:
        state.ordp1coeffprev = ordp1coeff[0]
        for i_1 in range(dim):
            gsl_vector_set(svec, i_1, abscorscaled.data[0][abscorscaled.data[1] + i_1 * abscorscaled.stride])
    if state.ordwait == 0:
        if ord - ordprev_b[ordprev_o] & 18446744073709551615 == 0:
            msbdf_eval_order(abscorscaled, tempvec, svec, errcoeff[0], dim, errlev, ordm1coeff[0], ordp1coeff[0], state.ordp1coeffprev, ordp2coeff[0], hprev, h, z, (_Field(state, 'ord'), 0))
            state.ordwait = state.ord + 2
        else:
            state.ordwait = 2
    for i_1 in range(4, 0, -1):
        hprev_b[hprev_o + i_1] = hprev_b[hprev_o + (i_1 - 1)]
        ordprev_b[ordprev_o + i_1] = ordprev_b[ordprev_o + (i_1 - 1)]
    hprev_b[hprev_o] = h
    ordprev_b[ordprev_o] = ord
    state.tprev = t
    state.ordwait = state.ordwait - 1 & 18446744073709551615
    state.ni += 1
    state.gammaprev = gamma[0]
    state.nJ += 1
    state.nM += 1
    return 0

def msbdf_set_driver(vstate, d):
    state = _ps(vstate, msbdf_state_t)
    state.driver = d
    return 0

def msbdf_reset(vstate, dim):
    state = _ps(vstate, msbdf_state_t)
    state.ni = 0
    state.ord = 1
    state.ordwait = 2
    state.ordwaitbackup = 2
    state.failord = 0
    state.failt = _nan
    state.tprev = _nan
    state.gammaprev = 1.0
    state.gammaprevbackup = 1.0
    state.nJ = 0
    state.nM = 0
    state.failcount = 0
    state.ordp1coeffprev = 0.0
    _fill(state.hprev, 5, 0.0)
    _fill(state.hprevbackup, 5, 0.0)
    _fill(state.z, 6 * dim, 0.0)
    _fill(state.zbackup, 6 * dim, 0.0)
    for i in range(5):
        state.ordprev[0][state.ordprev[1] + i] = 1
        state.ordprevbackup[0][state.ordprevbackup[1] + i] = 1
    return 0

def msbdf_order(vstate):
    state = _ps(vstate, msbdf_state_t)
    return state.ord

def msbdf_free(vstate):
    state = _ps(vstate, msbdf_state_t)
    gsl_vector_free(state.rhs)
    gsl_permutation_free(state.p)
    gsl_matrix_free(state.M)
    gsl_matrix_free(state.dfdy)
    gsl_vector_free(state.tempvec)
    gsl_vector_free(state.svec)
    gsl_vector_free(state.relcor)
    gsl_vector_free(state.abscor)
    gsl_vector_free(state.abscorscaled)
msbdf_type = gsl_odeiv2_step_type('msbdf', 1, 1, msbdf_alloc, msbdf_apply, msbdf_set_driver, msbdf_reset, msbdf_order, msbdf_free)
gsl_odeiv2_step_msbdf = msbdf_type
from ..blas.blas import gsl_blas_dnrm2
from .._err import gsl_error
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_solve
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.oper import gsl_matrix_scale
from ..ode_initval2.control import gsl_odeiv2_control_errlevel
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
