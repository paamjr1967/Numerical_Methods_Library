"""Translated from movstat/apply.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_apply_accum(endtype, x, accum, accum_params, y, z, w):
    if x.size != y.size:
        gsl_error('input and output vectors must have same length', 19)
        return 19
    elif z is not None and x.size != z.size:
        gsl_error('input and output vectors must have same length', 19)
        return 19
    else:
        n = x.size
        H = w.H
        J = w.J
        x1 = 0.0
        xN = 0.0
        result = [0.0] * 2
        accum.init(w.K, w.state)
        if endtype != 2:
            if endtype == 0:
                x1 = 0.0
                xN = 0.0
            elif endtype == 1:
                x1 = x.data[0][x.data[1] + 0 * x.stride]
                xN = x.data[0][x.data[1] + (n - 1) * x.stride]
            for i in range(H):
                accum.insert(x1, w.state)
        elif accum.delete_oldest is None:
            idx1 = n - J - H if n - J - H > 0 else 0
            idx2 = n - 1
            for i in range(idx1, idx2 + 1):
                w.work[0][w.work[1] + (i - idx1)] = x.data[0][x.data[1] + i * x.stride]
        for i in range(n):
            xi = x.data[0][x.data[1] + i * x.stride]
            idx = i - J
            accum.insert(xi, w.state)
            if idx >= 0:
                accum.get(accum_params, (result, 0), w.state)
                gsl_vector_set(y, idx, result[0])
                if z is not None:
                    gsl_vector_set(z, idx, result[1])
        if endtype == 2:
            idx1 = n - J if n - J > 0 else 0
            idx2 = n - 1
            if accum.delete_oldest is None:
                wsize = n - (n - J - H if n - J - H > 0 else 0)
                for i in range(idx1, idx2 + 1):
                    nsamp = n - (i - H if i - H > 0 else 0)
                    accum.init(w.K, w.state)
                    for j in range(wsize - nsamp, wsize):
                        accum.insert(w.work[0][w.work[1] + j], w.state)
                    accum.get(accum_params, (result, 0), w.state)
                    gsl_vector_set(y, i, result[0])
                    if z is not None:
                        gsl_vector_set(z, i, result[1])
            else:
                for i in range(idx1, idx2 + 1):
                    if i - H > 0:
                        accum.delete_oldest(w.state)
                    accum.get(accum_params, (result, 0), w.state)
                    gsl_vector_set(y, i, result[0])
                    if z is not None:
                        gsl_vector_set(z, i, result[1])
        else:
            for i in range(J):
                idx = n - J + i
                accum.insert(xN, w.state)
                if idx >= 0:
                    accum.get(accum_params, (result, 0), w.state)
                    gsl_vector_set(y, idx, result[0])
                    if z is not None:
                        gsl_vector_set(z, idx, result[1])
        return 0

def gsl_movstat_apply(endtype, F, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_userfunc, F, y, None, w)
    return status
from .._err import gsl_error
from ..movstat.funcacc import gsl_movstat_accum_userfunc
from ..vector.vector import gsl_vector_get, gsl_vector_set
