"""Translated from monte/vegas.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Michael Booth
Copyright (C) 2009 Brian Gough
Author: MJB
Modified by: Brian Gough, 12/2000
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _fflush, _floor, _fprintf, _i32, _imod, _int, _log, _pow, _sqrt
from .._types import gsl_monte_vegas_state

def gsl_monte_vegas_integrate(f, xl, xu, dim, calls, r, state, result, abserr):
    xl_b, xl_o = xl or _N
    xu_b, xu_o = xu or _N
    if dim != state.dim:
        gsl_error('number of dimensions must match allocated size', 4)
        return 4
    for i in range(dim):
        if xu_b[xu_o + i] <= xl_b[xl_o + i]:
            gsl_error('xu must be greater than xl', 4)
            return 4
        if xu_b[xu_o + i] - xl_b[xl_o + i] > 1.7976931348623157e+308:
            gsl_error('Range of integration is too large, please rescale', 4)
            return 4
    if state.stage == 0:
        init_grid(state, xl, xu, dim)
        if state.verbose >= 0:
            print_lim(state, xl, xu, dim)
    if state.stage <= 1:
        state.wtd_int_sum = 0.0
        state.sum_wgts = 0.0
        state.chi_sum = 0.0
        state.it_num = 1
        state.samples = 0
        state.chisq = 0.0
        state.fscale = 0.0
    if state.stage <= 2:
        bins = state.bins_max
        boxes = 1
        if state.mode != 0:
            boxes = _int(_floor(_pow(calls / 2.0, 1.0 / dim if dim else _fdiv(1.0, dim)))) & 4294967295
            state.mode = 1
            if 2 * boxes & 18446744073709551615 >= state.bins_max:
                box_per_bin = boxes // state.bins_max if boxes // state.bins_max > 1 else 1
                bins = boxes // (box_per_bin & 4294967295) if boxes // (box_per_bin & 4294967295) < state.bins_max else state.bins_max
                boxes = box_per_bin * bins & 4294967295
                state.mode = -1
        tot_boxes = gsl_pow_int(float(boxes), dim)
        state.calls_per_box = _int((calls / tot_boxes if tot_boxes else _fdiv(calls, tot_boxes)) if (calls / tot_boxes if tot_boxes else _fdiv(calls, tot_boxes)) > 2.0 else 2.0) & 4294967295
        calls = _int(state.calls_per_box * tot_boxes)
        state.jac = state.vol * _pow(float(bins), float(dim)) / calls if calls else _fdiv(state.vol * _pow(float(bins), float(dim)), calls)
        state.boxes = boxes
        if bins != state.bins:
            resize_grid(state, bins)
            if state.verbose > 1:
                print_grid(state, dim)
        if state.verbose >= 0:
            print_head(state, dim, calls, state.it_num, state.bins, state.boxes)
    state.it_start = state.it_num
    cum_int = 0.0
    cum_sig = 0.0
    it = 0
    while it < state.iterations:
        intgrl = 0.0
        intgrl_sq = 0.0
        tss = 0.0
        calls_per_box = state.calls_per_box
        jacbin = state.jac
        x = state.x
        bin = state.bin
        state.it_num = state.it_start + it
        reset_grid_values(state)
        init_box_coord(state, state.box)
        while True:
            m = 0.0
            q = 0.0
            f_sq_sum = 0.0
            for k in range(calls_per_box):
                bin_vol = [0.0]
                random_point(x, bin, (bin_vol, 0), state.box, xl, xu, state, r)
                fval = jacbin * bin_vol[0] * f.f(x, f.dim, f.params)
                if (state.fscale == 0.0 and fval != 0.0) and gsl_finite(fval):
                    e = [0]
                    gsl_frexp(fval, (e, 0))
                    state.fscale = gsl_ldexp(1.0, -e[0])
                if state.fscale != 0.0:
                    fval *= state.fscale
                d = fval - m
                m += _fdiv(d, k + 1.0)
                q += d * d * _fdiv(k, k + 1.0)
                if state.mode != -1:
                    f_sq = fval * fval
                    accumulate_distribution(state, bin, f_sq)
            intgrl += m * calls_per_box
            f_sq_sum = q * calls_per_box
            tss += f_sq_sum
            if state.mode == -1:
                accumulate_distribution(state, bin, f_sq_sum)
            if not change_box_coord(state, state.box):
                break
        var = _fdiv(tss, calls_per_box - 1.0)
        if var > 0.0 and gsl_finite(1.0 / var if var else _fdiv(1.0, var)):
            wgt = 1.0 / var if var else _fdiv(1.0, var)
        elif state.sum_wgts > 0.0:
            wgt = state.sum_wgts / state.samples if state.samples else _fdiv(state.sum_wgts, state.samples)
        else:
            wgt = 0.0
        intgrl_sq = intgrl * intgrl
        sig = _sqrt(var)
        state.result = (intgrl / state.fscale if state.fscale else _fdiv(intgrl, state.fscale)) if state.fscale != 0.0 else intgrl
        state.sigma = (sig / state.fscale if state.fscale else _fdiv(sig, state.fscale)) if state.fscale != 0.0 else sig
        if wgt > 0.0:
            sum_wgts = state.sum_wgts
            wtd_int_sum = state.wtd_int_sum
            m = (wtd_int_sum / sum_wgts if sum_wgts else _fdiv(wtd_int_sum, sum_wgts)) if sum_wgts > 0.0 else 0.0
            q = intgrl - m
            state.samples = state.samples + 1 & 4294967295
            state.sum_wgts += wgt
            state.wtd_int_sum += intgrl * wgt
            state.chi_sum += intgrl_sq * wgt
            cum_int = state.wtd_int_sum / state.sum_wgts if state.sum_wgts else _fdiv(state.wtd_int_sum, state.sum_wgts)
            cum_sig = _sqrt(1.0 / state.sum_wgts if state.sum_wgts else _fdiv(1.0, state.sum_wgts))
            if state.samples == 1:
                state.chisq = 0.0
            else:
                state.chisq *= state.samples - 2.0
                state.chisq += _fdiv(wgt, 1.0 + (wgt / sum_wgts if sum_wgts else _fdiv(wgt, sum_wgts))) * q * q
                state.chisq = _fdiv(state.chisq, state.samples - 1.0)
        else:
            cum_int += _fdiv(intgrl - cum_int, it + 1.0)
            cum_sig = 0.0
        if state.verbose >= 0:
            sc = (1.0 / state.fscale if state.fscale else _fdiv(1.0, state.fscale)) if state.fscale != 0.0 else 1.0
            print_res(state, state.it_num, intgrl * sc, sig * sc, cum_int * sc, cum_sig * sc, state.chisq)
            if it + 1 == state.iterations and state.verbose > 0:
                print_grid(state, dim)
        if state.verbose > 1:
            print_dist(state, dim)
        refine_grid(state)
        if state.verbose > 1:
            print_grid(state, dim)
        it += 1
    state.stage = 1
    if state.fscale != 0.0:
        cum_int = cum_int / state.fscale if state.fscale else _fdiv(cum_int, state.fscale)
        cum_sig = cum_sig / state.fscale if state.fscale else _fdiv(cum_sig, state.fscale)
    result[0][result[1]] = cum_int
    abserr[0][abserr[1]] = cum_sig
    return 0

def gsl_monte_vegas_alloc(dim):
    s = gsl_monte_vegas_state()
    if s is None:
        gsl_error('failed to allocate space for vegas state struct', 8)
        return None
    s.delx = ([0.0] * dim, 0)
    if s.delx is None:
        gsl_error('failed to allocate space for delx', 8)
        return None
    s.d = ([0.0] * (50 * dim), 0)
    if s.d is None:
        gsl_error('failed to allocate space for d', 8)
        return None
    s.xi = ([0.0] * (51 * dim), 0)
    if s.xi is None:
        gsl_error('failed to allocate space for xi', 8)
        return None
    s.xin = ([0.0] * 51, 0)
    if s.xin is None:
        gsl_error('failed to allocate space for xin', 8)
        return None
    s.weight = ([0.0] * 50, 0)
    if s.weight is None:
        gsl_error('failed to allocate space for xin', 8)
        return None
    s.box = ([0] * dim, 0)
    if s.box is None:
        gsl_error('failed to allocate space for box', 8)
        return None
    s.bin = ([0] * dim, 0)
    if s.bin is None:
        gsl_error('failed to allocate space for bin', 8)
        return None
    s.x = ([0.0] * dim, 0)
    if s.x is None:
        gsl_error('failed to allocate space for x', 8)
        return None
    s.dim = dim
    s.bins_max = 50
    gsl_monte_vegas_init(s)
    return s

def gsl_monte_vegas_init(state):
    state.stage = 0
    state.fscale = 0.0
    state.alpha = 1.5
    state.verbose = -1
    state.iterations = 5
    state.mode = 1
    state.chisq = 0.0
    state.bins = state.bins_max
    state.ostream = 'stdout'
    return 0

def gsl_monte_vegas_free(s):
    if not s is not None:
        return

def gsl_monte_vegas_chisq(s):
    return s.chisq

def gsl_monte_vegas_runval(s, result, sigma):
    result[0][result[1]] = s.result
    sigma[0][sigma[1]] = s.sigma

def gsl_monte_vegas_params_get(s, p):
    p.alpha = s.alpha
    p.iterations = s.iterations
    p.stage = s.stage
    p.mode = s.mode
    p.verbose = s.verbose
    p.ostream = s.ostream

def gsl_monte_vegas_params_set(s, p):
    s.alpha = p.alpha
    s.iterations = p.iterations
    s.stage = p.stage
    s.mode = p.mode
    s.verbose = p.verbose
    s.ostream = p.ostream

def init_box_coord(s, box):
    box_b, box_o = box or _N
    dim = s.dim
    for i in range(dim):
        box_b[box_o + i] = 0

def change_box_coord(s, box):
    box_b, box_o = box or _N
    j = _i32(s.dim - 1)
    ng = _i32(s.boxes)
    while j >= 0:
        box_b[box_o + j] = _imod(box_b[box_o + j] + 1, ng)
        if box_b[box_o + j] != 0:
            return 1
        j -= 1
    return 0

def init_grid(s, xl, xu, dim):
    xl_b, xl_o = xl or _N
    xu_b, xu_o = xu or _N
    vol = 1.0
    s.bins = 1
    for j in range(dim):
        dx = xu_b[xu_o + j] - xl_b[xl_o + j]
        s.delx[0][s.delx[1] + j] = dx
        vol *= dx
        s.xi[0][s.xi[1] + (0 * s.dim + j)] = 0.0
        s.xi[0][s.xi[1] + (s.dim + j)] = 1.0
    s.vol = vol

def reset_grid_values(s):
    dim = s.dim
    bins = s.bins
    for i in range(bins):
        for j in range(dim):
            s.d[0][s.d[1] + (i * s.dim + j)] = 0.0

def accumulate_distribution(s, bin, y):
    bin_b, bin_o = bin or _N
    dim = s.dim
    for j in range(dim):
        i = bin_b[bin_o + j]
        s.d[0][s.d[1] + (i * s.dim + j)] += y

def random_point(x, bin, bin_vol, box, xl, xu, s, r):
    x_b, x_o = x or _N
    bin_b, bin_o = bin or _N
    box_b, box_o = box or _N
    xl_b, xl_o = xl or _N
    vol = 1.0
    dim = s.dim
    bins = s.bins
    boxes = s.boxes
    for j in range(dim):
        z = ((box_b[box_o + j] + gsl_rng_uniform_pos(r)) / boxes if boxes else _fdiv(box_b[box_o + j] + gsl_rng_uniform_pos(r), boxes)) * bins
        k = _int(z)
        bin_b[bin_o + j] = k
        if k == 0:
            bin_width = s.xi[0][s.xi[1] + (s.dim + j)]
            y = z * bin_width
        else:
            bin_width = s.xi[0][s.xi[1] + ((k + 1) * s.dim + j)] - s.xi[0][s.xi[1] + (k * s.dim + j)]
            y = s.xi[0][s.xi[1] + (k * s.dim + j)] + (z - k) * bin_width
        x_b[x_o + j] = xl_b[xl_o + j] + y * s.delx[0][s.delx[1] + j]
        vol *= bin_width
    bin_vol[0][bin_vol[1]] = vol

def resize_grid(s, bins):
    dim = s.dim
    pts_per_bin = _fdiv(float(s.bins), float(bins))
    for j in range(dim):
        xnew = 0.0
        dw = 0.0
        i = 1
        for k in range(1, s.bins + 1):
            dw += 1.0
            xold = xnew
            xnew = s.xi[0][s.xi[1] + (k * s.dim + j)]
            while dw > pts_per_bin:
                dw -= pts_per_bin
                s.xin[0][s.xin[1] + i] = xnew - (xnew - xold) * dw
                i += 1
        for k in range(1, bins):
            s.xi[0][s.xi[1] + (k * s.dim + j)] = s.xin[0][s.xin[1] + k]
        s.xi[0][s.xi[1] + (bins * s.dim + j)] = 1.0
    s.bins = bins

def refine_grid(s):
    dim = s.dim
    bins = s.bins
    for j in range(dim):
        weight = s.weight
        weight_b, weight_o = weight or _N
        oldg = s.d[0][s.d[1] + (0 * s.dim + j)]
        newg = s.d[0][s.d[1] + (s.dim + j)]
        s.d[0][s.d[1] + (0 * s.dim + j)] = (oldg + newg) / 2.0
        grid_tot_j = s.d[0][s.d[1] + (0 * s.dim + j)]
        for i in range(1, bins - 1 & 18446744073709551615):
            rc = oldg + newg
            oldg = newg
            newg = s.d[0][s.d[1] + ((i + 1) * s.dim + j)]
            s.d[0][s.d[1] + (i * s.dim + j)] = (rc + newg) / 3.0
            grid_tot_j += s.d[0][s.d[1] + (i * s.dim + j)]
        else:
            i = max(1, bins - 1 & 18446744073709551615)
        s.d[0][s.d[1] + ((bins - 1) * s.dim + j)] = (newg + oldg) / 2.0
        grid_tot_j += s.d[0][s.d[1] + ((bins - 1) * s.dim + j)]
        tot_weight = 0.0
        for i in range(bins):
            weight_b[weight_o + i] = 0.0
            if s.d[0][s.d[1] + (i * s.dim + j)] > 0.0:
                oldg = _fdiv(grid_tot_j, s.d[0][s.d[1] + (i * s.dim + j)])
                weight_b[weight_o + i] = _pow(_fdiv((oldg - 1.0) / oldg if oldg else _fdiv(oldg - 1.0, oldg), _log(oldg)), s.alpha)
            tot_weight += weight_b[weight_o + i]
        else:
            i = max(0, bins)
        pts_per_bin = tot_weight / bins if bins else _fdiv(tot_weight, bins)
        xnew = 0.0
        dw = 0.0
        i = 1
        for k in range(bins):
            dw += weight_b[weight_o + k]
            xold = xnew
            xnew = s.xi[0][s.xi[1] + ((k + 1) * s.dim + j)]
            while dw > pts_per_bin:
                dw -= pts_per_bin
                s.xin[0][s.xin[1] + i] = xnew - _fdiv((xnew - xold) * dw, weight_b[weight_o + k])
                i += 1
        for k in range(1, bins):
            s.xi[0][s.xi[1] + (k * s.dim + j)] = s.xin[0][s.xin[1] + k]
        s.xi[0][s.xi[1] + (bins * s.dim + j)] = 1.0

def print_lim(state, xl, xu, dim):
    xl_b, xl_o = xl or _N
    xu_b, xu_o = xu or _N
    _fprintf(state.ostream, 'The limits of integration are:\n')
    for j in range(dim):
        _fprintf(state.ostream, '\nxl[%lu]=%f    xu[%lu]=%f', j, xl_b[xl_o + j], j, xu_b[xu_o + j])
    _fprintf(state.ostream, '\n')
    _fflush(state.ostream)

def print_head(state, num_dim, calls, it_num, bins, boxes):
    _fprintf(state.ostream, '\nnum_dim=%lu, calls=%lu, it_num=%d, max_it_num=%d ', num_dim, calls, it_num, state.iterations)
    _fprintf(state.ostream, 'verb=%d, alph=%.2f,\nmode=%d, bins=%d, boxes=%d\n', state.verbose, state.alpha, state.mode, bins, boxes)
    _fprintf(state.ostream, '\n       single.......iteration                   ')
    _fprintf(state.ostream, 'accumulated......results   \n')
    _fprintf(state.ostream, 'iteration     integral    sigma             integral   ')
    _fprintf(state.ostream, '      sigma     chi-sq/it\n\n')
    _fflush(state.ostream)

def print_res(state, itr, res, err, cum_res, cum_err, chi_sq):
    _fprintf(state.ostream, '%4d        %6.4e %10.2e          %6.4e      %8.2e  %10.2e\n', itr, res, err, cum_res, cum_err, chi_sq)
    _fflush(state.ostream)

def print_dist(state, dim):
    p = state.verbose
    if p < 1:
        return
    for j in range(dim):
        _fprintf(state.ostream, '\n axis %lu \n', j)
        _fprintf(state.ostream, '      x   g\n')
        i = 0
        while i < state.bins:
            _fprintf(state.ostream, 'weight [%11.2e , %11.2e] = ', state.xi[0][state.xi[1] + (i * state.dim + j)], state.xi[0][state.xi[1] + ((i + 1) * state.dim + j)])
            _fprintf(state.ostream, ' %11.2e\n', state.d[0][state.d[1] + (i * state.dim + j)])
            i = i + 1 & 18446744073709551615
        _fprintf(state.ostream, '\n')
    _fprintf(state.ostream, '\n')
    _fflush(state.ostream)

def print_grid(state, dim):
    p = state.verbose
    if p < 1:
        return
    for j in range(dim):
        _fprintf(state.ostream, '\n axis %lu \n', j)
        _fprintf(state.ostream, '      x   \n')
        i = 0
        while i <= state.bins:
            _fprintf(state.ostream, '%11.2e', state.xi[0][state.xi[1] + (i * state.dim + j)])
            if i % 5 == 4:
                _fprintf(state.ostream, '\n')
            i = i + 1 & 18446744073709551615
        _fprintf(state.ostream, '\n')
    _fprintf(state.ostream, '\n')
    _fflush(state.ostream)
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..sys.ldfrexp import gsl_frexp, gsl_ldexp
from ..sys.pow_int import gsl_pow_int
from ..rng.inline import gsl_rng_uniform_pos
