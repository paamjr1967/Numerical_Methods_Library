"""Translated from ode-initval2/msadams.c of the GNU Scientific Library 2.9.
Copyright (C) 2009, 2010 Tuomo Keskitalo
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _N, _Struct, _cpy, _fdiv, _fill, _i32, _nan, _pow, _printf, _ps, _sqrt
from .._types import gsl_odeiv2_step_type

class msadams_state_t(_Struct):
    __slots__ = ('z', 'zbackup', 'ytmp', 'ytmp2', 'pc', 'l', 'hprev', 'hprevbackup', 'errlev', 'abscor', 'relcor', 'svec', 'tempvec', 'driver', 'ni', 'ord', 'ordprev', 'ordprevbackup', 'tprev', 'ordwait', 'ordwaitbackup', 'failord', 'failt', 'ordm1coeff', 'ordp1coeffprev', 'failcount')

    def __init__(self, z=None, zbackup=None, ytmp=None, ytmp2=None, pc=None, l=None, hprev=None, hprevbackup=None, errlev=None, abscor=None, relcor=None, svec=None, tempvec=None, driver=None, ni=0, ord=0, ordprev=0, ordprevbackup=0, tprev=0.0, ordwait=0, ordwaitbackup=0, failord=0, failt=0.0, ordm1coeff=0.0, ordp1coeffprev=0.0, failcount=0):
        self.z = z
        self.zbackup = zbackup
        self.ytmp = ytmp
        self.ytmp2 = ytmp2
        self.pc = pc
        self.l = l
        self.hprev = hprev
        self.hprevbackup = hprevbackup
        self.errlev = errlev
        self.abscor = abscor
        self.relcor = relcor
        self.svec = svec
        self.tempvec = tempvec
        self.driver = driver
        self.ni = ni
        self.ord = ord
        self.ordprev = ordprev
        self.ordprevbackup = ordprevbackup
        self.tprev = tprev
        self.ordwait = ordwait
        self.ordwaitbackup = ordwaitbackup
        self.failord = failord
        self.failt = failt
        self.ordm1coeff = ordm1coeff
        self.ordp1coeffprev = ordp1coeffprev
        self.failcount = failcount

    def copy(self):
        return msadams_state_t(self.z, self.zbackup, self.ytmp, self.ytmp2, self.pc, self.l, self.hprev, self.hprevbackup, self.errlev, self.abscor, self.relcor, self.svec, self.tempvec, self.driver, self.ni, self.ord, self.ordprev, self.ordprevbackup, self.tprev, self.ordwait, self.ordwaitbackup, self.failord, self.failt, self.ordm1coeff, self.ordp1coeffprev, self.failcount)

def msadams_alloc(dim):
    state = msadams_state_t()
    if state is None:
        gsl_error('failed to allocate space for msadams_state', 8)
        return None
    state.z = ([0.0] * (13 * dim), 0)
    if state.z is None:
        gsl_error('failed to allocate space for z', 8)
        return None
    state.zbackup = ([0.0] * (13 * dim), 0)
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
    state.pc = ([0.0] * 13, 0)
    if state.pc is None:
        gsl_error('failed to allocate space for pc', 8)
        return None
    state.l = ([0.0] * 13, 0)
    if state.l is None:
        gsl_error('failed to allocate space for l', 8)
        return None
    state.hprev = ([0.0] * 12, 0)
    if state.hprev is None:
        gsl_error('failed to allocate space for hprev', 8)
        return None
    state.hprevbackup = ([0.0] * 12, 0)
    if state.hprevbackup is None:
        gsl_error('failed to allocate space for hprevbackup', 8)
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
    msadams_reset(state, dim)
    state.driver = None
    return state

def msadams_failurehandler(vstate, dim, t):
    state = _ps(vstate, msadams_state_t)
    ord = state.ord
    if ((ord > 1 and ord - state.ordprev & 18446744073709551615 == 0) and ord == state.failord) and t == state.failt:
        state.ord = state.ord - 1 & 18446744073709551615
    state.failord = ord
    state.failt = t
    state.ni += 1
    if ord == 1:
        msadams_reset(vstate, dim)
    return 0

def msadams_calccoeffs(ord, ordwait, h, hprev, pc, l, errcoeff, ordm1coeff, ordp1coeff, ordp2coeff):
    hprev_b, hprev_o = hprev or _N
    pc_b, pc_o = pc or _N
    l_b, l_o = l or _N
    if ord == 1:
        l_b[l_o] = 1.0
        l_b[l_o + 1] = 1.0
        errcoeff[0][errcoeff[1]] = 0.5
        ordp1coeff[0][ordp1coeff[1]] = 1.0
        ordp2coeff[0][ordp2coeff[1]] = 12.0
    else:
        hsum = h
        st1 = 0.0
        st2 = 0.0
        _fill(pc, 13, 0.0)
        pc_b[pc_o] = 1.0
        for i in range(1, ord):
            if i == ord - 1 & 18446744073709551615 and ordwait == 1:
                s = 1
                ordm1coeff[0][ordm1coeff[1]] = 0.0
                for j in range(ord - 1 & 18446744073709551615):
                    ordm1coeff[0][ordm1coeff[1]] += _fdiv(s * pc_b[pc_o + j], j + 2)
                    s = -s
                ordm1coeff[0][ordm1coeff[1]] = _fdiv(pc_b[pc_o + (ord - 2)], ord * ordm1coeff[0][ordm1coeff[1]])
            for j in range(i, 0, -1):
                pc_b[pc_o + j] += pc_b[pc_o + (j - 1)] * h / hsum if hsum else _fdiv(pc_b[pc_o + (j - 1)] * h, hsum)
            hsum += hprev_b[hprev_o + (i - 1)]
        s = 1
        for i in range(ord):
            st1 += _fdiv(s * pc_b[pc_o + i], i + 1.0)
            s = -s
        s = 1
        for i in range(ord):
            st2 += _fdiv(s * pc_b[pc_o + i], i + 2.0)
            s = -s
        _fill(l, 13, 0.0)
        l_b[l_o] = 1.0
        for i in range(1, ord + 1):
            l_b[l_o + i] = _fdiv(pc_b[pc_o + (i - 1)], i * st1)
        errcoeff[0][errcoeff[1]] = (h / hsum if hsum else _fdiv(h, hsum)) * (st2 / st1 if st1 else _fdiv(st2, st1))
        if ordwait < 2:
            s = 1
            ordp1coeff[0][ordp1coeff[1]] = _fdiv(hsum, h * l_b[l_o + ord])
            ordp2coeff[0][ordp2coeff[1]] = 0.0
            for i in range(ord, 0, -1):
                pc_b[pc_o + i] += pc_b[pc_o + (i - 1)] * (h / hsum if hsum else _fdiv(h, hsum))
            for i in range(ord + 1):
                ordp2coeff[0][ordp2coeff[1]] += _fdiv(s * pc_b[pc_o + i], i + 2)
                s = -s
            ordp2coeff[0][ordp2coeff[1]] = _fdiv((ord + 1) * st1, ordp2coeff[0][ordp2coeff[1]])
    return 0

def msadams_corrector(vstate, sys, t, h, dim, z, errlev, l, errcoeff, abscor, relcor, ytmp, ytmp2):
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
        msadams_failurehandler(vstate, dim, t)
        return s
    gsl_vector_set_zero(abscor)
    for mi in range(max_iter):
        safety = 0.3
        safety2 = 0.1
        for i in range(dim):
            ytmp_b[ytmp_o + i] *= h
            ytmp_b[ytmp_o + i] -= z_b[z_o + (dim + i)]
            ytmp_b[ytmp_o + i] = _fdiv(ytmp_b[ytmp_o + i], l_b[l_o + 1])
            ytmp2_b[ytmp2_o + i] = z_b[z_o + (0 * dim + i)] + ytmp_b[ytmp_o + i]
        for i in range(dim):
            gsl_vector_set(relcor, i, _fdiv(ytmp_b[ytmp_o + i] - abscor.data[0][abscor.data[1] + i * abscor.stride], errlev_b[errlev_o + i]))
            gsl_vector_set(abscor, i, ytmp_b[ytmp_o + i])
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
            msadams_failurehandler(vstate, dim, t)
            return -1
        s = sys.function(t + h, ytmp2, ytmp, sys.params)
        if s == 9:
            return s
        if s != 0:
            msadams_failurehandler(vstate, dim, t)
            return s
        stepnormprev = stepnorm
    else:
        mi = max(0, max_iter)
    if mi == max_iter:
        msadams_failurehandler(vstate, dim, t)
        return -1
    return 0

def msadams_eval_order(abscor, tempvec, svec, errcoeff, dim, errlev, ordm1coeff, ordp1coeff, ordp1coeffprev, ordp2coeff, hprev, h, z, ord, ordwait):
    errlev_b, errlev_o = errlev or _N
    z_b, z_o = z or _N
    ordest = 0.0
    ordm1est = 0.0
    ordp1est = 0.0
    safety = 1e-06
    bias = 6.0
    bias2 = 10.0
    ordest = _fdiv(1.0, _pow(_fdiv(bias * gsl_blas_dnrm2(abscor), _sqrt(float(dim))) * errcoeff, _fdiv(1.0, ord[0][ord[1]] + 1)) + safety)
    if ord[0][ord[1]] > 1:
        for i in range(dim):
            gsl_vector_set(tempvec, i, _fdiv(z_b[z_o + (ord[0][ord[1]] * dim + i)], errlev_b[errlev_o + i]))
        ordm1est = _fdiv(1.0, _pow(_fdiv(bias * gsl_blas_dnrm2(tempvec), _sqrt(float(dim))) / ordm1coeff if ordm1coeff else _fdiv(_fdiv(bias * gsl_blas_dnrm2(tempvec), _sqrt(float(dim))), ordm1coeff), _fdiv(1.0, ord[0][ord[1]])) + safety)
    else:
        ordm1est = 0.0
    if ord[0][ord[1]] < 12:
        c = (-ordp1coeff / ordp1coeffprev if ordp1coeffprev else _fdiv(-ordp1coeff, ordp1coeffprev)) * _pow(_fdiv(h, hprev[0][hprev[1] + 1]), float(ord[0][ord[1]] + 1))
        for i in range(dim):
            gsl_vector_set(svec, i, svec.data[0][svec.data[1] + i * svec.stride] * c + abscor.data[0][abscor.data[1] + i * abscor.stride])
        ordp1est = _fdiv(1.0, _pow(_fdiv(bias2 * gsl_blas_dnrm2(svec), _sqrt(float(dim))) / ordp2coeff if ordp2coeff else _fdiv(_fdiv(bias2 * gsl_blas_dnrm2(svec), _sqrt(float(dim))), ordp2coeff), _fdiv(1.0, ord[0][ord[1]] + 2)) + safety)
    else:
        ordp1est = 0.0
    min_incr = 1.5
    if (ordm1est > ordest and ordm1est > ordp1est) and ordm1est > min_incr:
        ord[0][ord[1]] = ord[0][ord[1]] - 1 & 18446744073709551615
    elif (ordp1est > ordest and ordp1est > ordm1est) and ordp1est > min_incr:
        ord[0][ord[1]] = ord[0][ord[1]] + 1
    ordwait[0][ordwait[1]] = ord[0][ord[1]] + 2
    return 0

def msadams_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    dydt_in_b, dydt_in_o = dydt_in or _N
    state = _ps(vstate, msadams_state_t)
    z = state.z
    z_b, z_o = z or _N
    zbackup = state.zbackup
    ytmp = state.ytmp
    ytmp2 = state.ytmp2
    pc = state.pc
    l = state.l
    l_b, l_o = l or _N
    hprev = state.hprev
    hprev_b, hprev_o = hprev or _N
    hprevbackup = state.hprevbackup
    errlev = state.errlev
    errlev_b, errlev_o = errlev or _N
    abscor = state.abscor
    relcor = state.relcor
    svec = state.svec
    tempvec = state.tempvec
    ord = state.ord
    ordm1coeff = [0.0]
    ordp1coeff = [0.0]
    ordp2coeff = [0.0]
    errcoeff = [0.0]
    if state.ni > 0 and (t == state.tprev or t == state.failt):
        if state.ni == 1:
            msadams_reset(vstate, dim)
        else:
            if ord > state.ordprev:
                state.ord = state.ordprev
                ord = state.ord
            _cpy(z, zbackup, 13 * dim)
            _cpy(hprev, hprevbackup, 12)
            state.ordprev = state.ordprevbackup
            state.ordwait = state.ordwaitbackup
        state.failcount += 1
        max_failcount = 3
        if state.failcount > max_failcount and state.ni > 1:
            msadams_reset(vstate, dim)
            ord = state.ord
        elif state.ordprev - ord >= 2:
            msadams_reset(vstate, dim)
            ord = state.ord
    else:
        _cpy(zbackup, z, 13 * dim)
        _cpy(hprevbackup, hprev, 12)
        state.ordprevbackup = state.ordprev
        state.ordwaitbackup = state.ordwait
        state.failcount = 0
    if state.driver is None:
        return 3
    else:
        for i in range(dim):
            if dydt_in is not None:
                gsl_odeiv2_control_errlevel(state.driver.c, y_b[y_o + i], dydt_in_b[dydt_in_o + i], h, i, (errlev_b, errlev_o + i))
            else:
                gsl_odeiv2_control_errlevel(state.driver.c, y_b[y_o + i], 0.0, h, i, (errlev_b, errlev_o + i))
    if state.ni == 0:
        _fill(z, 13 * dim, 0.0)
        if dydt_in is not None:
            _cpy(ytmp, dydt_in, dim)
        else:
            s = sys.function(t, y, ytmp, sys.params)
            if s != 0:
                return s
        _cpy((z_b, z_o + 0 * dim), y, dim)
        _cpy((z_b, z_o + dim), ytmp, dim)
        for i in range(dim):
            z_b[z_o + (dim + i)] *= h
    deltaord = _i32(ord - state.ordprev)
    if deltaord > 1 or deltaord < -1:
        _printf('-- order change %d\n', deltaord)
        gsl_error('msadams_apply too large order change', 7)
        return 7
    if deltaord == 1:
        _fill((z_b, z_o + ord * dim), dim, 0.0)
    if deltaord == -1:
        hsum = 0.0
        _fill(l, 13, 0.0)
        l_b[l_o + 1] = 1.0
        for i in range(1, ord):
            hsum += hprev_b[hprev_o + (i - 1)]
            for j in range(i + 1, 0, -1):
                l_b[l_o + j] *= hsum / hprev_b[hprev_o] if hprev_b[hprev_o] else _fdiv(hsum, hprev_b[hprev_o])
                l_b[l_o + j] += l_b[l_o + (j - 1)]
        for i in range(1, ord):
            l_b[l_o + (i + 1)] = _fdiv((ord + 1) * l_b[l_o + i], i + 1)
        for i in range(2, ord + 1):
            for j in range(dim):
                z_b[z_o + (i * dim + j)] += -l_b[l_o + i] * z_b[z_o + ((ord + 1) * dim + j)]
    if state.ni > 0 and h != hprev_b[hprev_o]:
        hrel = h / hprev_b[hprev_o] if hprev_b[hprev_o] else _fdiv(h, hprev_b[hprev_o])
        coeff = hrel
        for i in range(1, ord + 1):
            for j in range(dim):
                z_b[z_o + (i * dim + j)] *= coeff
            coeff *= hrel
    msadams_calccoeffs(ord, state.ordwait, h, hprev, pc, l, (errcoeff, 0), (ordm1coeff, 0), (ordp1coeff, 0), (ordp2coeff, 0))
    for i in range(1, ord + 1):
        for j in range(ord, i - 1 & 18446744073709551615, -1):
            for k in range(dim):
                z_b[z_o + ((j - 1) * dim + k)] += z_b[z_o + (j * dim + k)]
    s = msadams_corrector(vstate, sys, t, h, dim, z, errlev, l, errcoeff[0], abscor, relcor, ytmp, ytmp2)
    if s != 0:
        return s
    for i in range(ord + 1):
        for j in range(dim):
            z_b[z_o + (i * dim + j)] += l_b[l_o + i] * abscor.data[0][abscor.data[1] + j * abscor.stride]
    if dydt_out is not None:
        s = sys.function(t + h, z, dydt_out, sys.params)
        if s == 9:
            return s
        if s != 0:
            msadams_failurehandler(vstate, dim, t)
            return s
    for i in range(dim):
        yerr_b[yerr_o + i] = abs(abscor.data[0][abscor.data[1] + i * abscor.stride]) * errcoeff[0]
    for i in range(dim):
        y_b[y_o + i] = z_b[z_o + (0 * dim + i)]
    for i in range(dim):
        gsl_vector_set(abscor, i, _fdiv(abscor.data[0][abscor.data[1] + i * abscor.stride], errlev_b[errlev_o + i]))
    if state.ordwait == 1 and ord < 12:
        state.ordp1coeffprev = ordp1coeff[0]
        state.ordm1coeff = ordm1coeff[0]
        for i in range(dim):
            gsl_vector_set(svec, i, abscor.data[0][abscor.data[1] + i * abscor.stride])
    if state.ordwait == 0:
        msadams_eval_order(abscor, tempvec, svec, errcoeff[0], dim, errlev, state.ordm1coeff, ordp1coeff[0], state.ordp1coeffprev, ordp2coeff[0], hprev, h, z, (_Field(state, 'ord'), 0), (_Field(state, 'ordwait'), 0))
    state.ordprev = ord
    for i in range(11, 0, -1):
        hprev_b[hprev_o + i] = hprev_b[hprev_o + (i - 1)]
    hprev_b[hprev_o] = h
    state.tprev = t
    state.ordwait = state.ordwait - 1 & 18446744073709551615
    state.ni += 1
    return 0

def msadams_set_driver(vstate, d):
    state = _ps(vstate, msadams_state_t)
    state.driver = d
    return 0

def msadams_reset(vstate, dim):
    state = _ps(vstate, msadams_state_t)
    state.ni = 0
    state.ord = 1
    state.ordprev = 1
    state.ordprevbackup = 1
    state.ordwait = 2
    state.ordwaitbackup = 2
    state.failord = 0
    state.failt = _nan
    state.failcount = 0
    _fill(state.hprev, 12, 0.0)
    _fill(state.z, 13 * dim, 0.0)
    return 0

def msadams_order(vstate):
    state = _ps(vstate, msadams_state_t)
    return state.ord

def msadams_free(vstate):
    state = _ps(vstate, msadams_state_t)
    gsl_vector_free(state.tempvec)
    gsl_vector_free(state.svec)
    gsl_vector_free(state.relcor)
    gsl_vector_free(state.abscor)
msadams_type = gsl_odeiv2_step_type('msadams', 1, 1, msadams_alloc, msadams_apply, msadams_set_driver, msadams_reset, msadams_order, msadams_free)
gsl_odeiv2_step_msadams = msadams_type
from ..blas.blas import gsl_blas_dnrm2
from .._err import gsl_error
from ..ode_initval2.control import gsl_odeiv2_control_errlevel
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
