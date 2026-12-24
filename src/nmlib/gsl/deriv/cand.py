"""Translated from deriv/cand.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ainc

class gsl_deriv_cand_filter(_Struct):
    __slots__ = ('name', 'filter')

    def __init__(self, name=None, filter=None):
        self.name = name
        self.filter = filter

    def copy(self):
        return gsl_deriv_cand_filter(self.name, self.filter)

class gsl_deriv_cand_select(_Struct):
    __slots__ = ('name', 'select')

    def __init__(self, name=None, select=None):
        self.name = name
        self.select = select

    def copy(self):
        return gsl_deriv_cand_select(self.name, self.select)

def filter_mad(der, err, cand):
    if der.size > 100:
        gsl_error('der size cannot exceed GSL_DERIV_MAX_STEPS', 19)
        return 19
    elif err.size != der.size:
        gsl_error('err has different size than der', 19)
        return 19
    else:
        alpha = 5.0
        n = der.size
        dfin = [0.0] * 100
        work = [0.0] * 100
        nfinite = 0
        for i in range(n):
            if gsl_finite(der.data[0][der.data[1] + i * der.stride]) and gsl_finite(err.data[0][err.data[1] + i * err.stride]):
                dfin[(nfinite := (nfinite + 1)) - 1] = der.data[0][der.data[1] + i * der.stride]
        cand.nkeep = 0
        if nfinite > 0:
            MAD = gsl_stats_mad((dfin, 0), 1, nfinite, (work, 0))
            median = gsl_stats_median((dfin, 0), 1, nfinite)
            tol = alpha * MAD if alpha * MAD > 2.220446049250313e-16 * abs(median) else 2.220446049250313e-16 * abs(median)
            for i in range(n):
                di = der.data[0][der.data[1] + i * der.stride]
                if (gsl_finite(der.data[0][der.data[1] + i * der.stride]) and gsl_finite(err.data[0][err.data[1] + i * err.stride])) and (abs(di - median) <= tol or MAD == 0.0):
                    cand.index[_ainc(cand, 'nkeep', 1, 1)] = i
        return 0

def filter_none(der, err, cand):
    n = der.size
    if n > 100:
        gsl_error('der size cannot exceed GSL_DERIV_MAX_STEPS', 19)
        return 19
    elif err.size != n:
        gsl_error('err has different size than der', 19)
        return 19
    else:
        cand.nkeep = 0
        for i in range(n):
            if gsl_finite(der.data[0][der.data[1] + i * der.stride]) and gsl_finite(err.data[0][err.data[1] + i * err.stride]):
                cand.index[_ainc(cand, 'nkeep', 1, 1)] = i
        return 0

def select_minerr(cand, der, err, steps, der_est, err_est, step_est, idx_est):
    n = der.size
    if cand.nkeep == 0:
        gsl_error('no finite derivative estimates, function may be undefined near x', 1)
        return 1
    elif err.size != n:
        gsl_error('err has different size than der', 19)
        return 19
    elif steps.size != n:
        gsl_error('steps has different size than der', 19)
        return 19
    else:
        minidx = cand.index[0]
        minerr = err.data[0][err.data[1] + minidx * err.stride]
        i = 1
        while i < cand.nkeep:
            idx = cand.index[i]
            ei = err.data[0][err.data[1] + idx * err.stride]
            if ei < minerr:
                minidx = idx
                minerr = ei
            i += 1
        der_est[0][der_est[1]] = der.data[0][der.data[1] + minidx * der.stride]
        err_est[0][err_est[1]] = err.data[0][err.data[1] + minidx * err.stride]
        step_est[0][step_est[1]] = steps.data[0][steps.data[1] + minidx * steps.stride]
        idx_est[0][idx_est[1]] = minidx
        return 0
filter_mad_type = gsl_deriv_cand_filter('MAD', filter_mad)
gsl_deriv_cand_filter_mad = filter_mad_type
filter_none_type = gsl_deriv_cand_filter('none', filter_none)
gsl_deriv_cand_filter_none = filter_none_type
select_minerr_type = gsl_deriv_cand_select('minerr', select_minerr)
gsl_deriv_cand_select_minerr = select_minerr_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..statistics.mad import gsl_stats_mad
from ..statistics.median import gsl_stats_median
from ..vector.vector import gsl_vector_get
