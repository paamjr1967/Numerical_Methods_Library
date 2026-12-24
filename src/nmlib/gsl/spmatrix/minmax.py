"""Translated from spmatrix/minmax.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_spmatrix_minmax(m, min_out, max_out):
    if m.nz == 0:
        gsl_error('matrix is empty', 4)
        return 4
    min_ = m.data[0][m.data[1]]
    max_ = m.data[0][m.data[1]]
    for n in range(1, m.nz):
        x = m.data[0][m.data[1] + n]
        if x < min_:
            min_ = x
        if x > max_:
            max_ = x
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_
    return 0

def gsl_spmatrix_min_index(m, imin_out, jmin_out):
    if m.nz == 0:
        gsl_error('matrix is empty', 4)
        return 4
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        min_ = Ad_b[Ad_o]
        imin = 0
        jmin = 0
        if m.sptype == 0:
            imin = m.i[0][m.i[1]]
            jmin = m.p[0][m.p[1]]
            for n in range(1, m.nz):
                x = m.data[0][m.data[1] + n]
                if x < min_:
                    min_ = x
                    imin = m.i[0][m.i[1] + n]
                    jmin = m.p[0][m.p[1] + n]
        elif m.sptype == 1:
            Ap = m.p
            for j in range(m.size2):
                for p in range(Ap[0][Ap[1] + j], Ap[0][Ap[1] + (j + 1)]):
                    if p == 0 or Ad_b[Ad_o + p] < min_:
                        min_ = Ad_b[Ad_o + p]
                        imin = m.i[0][m.i[1] + p]
                        jmin = j
        elif m.sptype == 2:
            Ap = m.p
            for i in range(m.size1):
                for p in range(Ap[0][Ap[1] + i], Ap[0][Ap[1] + (i + 1)]):
                    if p == 0 or Ad_b[Ad_o + p] < min_:
                        min_ = Ad_b[Ad_o + p]
                        imin = i
                        jmin = m.i[0][m.i[1] + p]
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        imin_out[0][imin_out[1]] = imin & 18446744073709551615
        jmin_out[0][jmin_out[1]] = jmin & 18446744073709551615
        return 0

def gsl_spmatrix_int_minmax(m, min_out, max_out):
    if m.nz == 0:
        gsl_error('matrix is empty', 4)
        return 4
    min_ = m.data[0][m.data[1]]
    max_ = m.data[0][m.data[1]]
    for n in range(1, m.nz):
        x = m.data[0][m.data[1] + n]
        if x < min_:
            min_ = x
        if x > max_:
            max_ = x
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_
    return 0

def gsl_spmatrix_int_min_index(m, imin_out, jmin_out):
    if m.nz == 0:
        gsl_error('matrix is empty', 4)
        return 4
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        min_ = Ad_b[Ad_o]
        imin = 0
        jmin = 0
        if m.sptype == 0:
            imin = m.i[0][m.i[1]]
            jmin = m.p[0][m.p[1]]
            for n in range(1, m.nz):
                x = m.data[0][m.data[1] + n]
                if x < min_:
                    min_ = x
                    imin = m.i[0][m.i[1] + n]
                    jmin = m.p[0][m.p[1] + n]
        elif m.sptype == 1:
            Ap = m.p
            for j in range(m.size2):
                for p in range(Ap[0][Ap[1] + j], Ap[0][Ap[1] + (j + 1)]):
                    if p == 0 or Ad_b[Ad_o + p] < min_:
                        min_ = Ad_b[Ad_o + p]
                        imin = m.i[0][m.i[1] + p]
                        jmin = j
        elif m.sptype == 2:
            Ap = m.p
            for i in range(m.size1):
                for p in range(Ap[0][Ap[1] + i], Ap[0][Ap[1] + (i + 1)]):
                    if p == 0 or Ad_b[Ad_o + p] < min_:
                        min_ = Ad_b[Ad_o + p]
                        imin = i
                        jmin = m.i[0][m.i[1] + p]
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        imin_out[0][imin_out[1]] = imin & 18446744073709551615
        jmin_out[0][jmin_out[1]] = jmin & 18446744073709551615
        return 0
from .._err import gsl_error
