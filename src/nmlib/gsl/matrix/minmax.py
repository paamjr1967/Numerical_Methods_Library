"""Translated from matrix/minmax.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _isnan

def gsl_matrix_max(m):
    M = m.size1
    N = m.size2
    tda = m.tda
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x > max_:
                max_ = x
            if _isnan(x):
                return x
    return max_

def gsl_matrix_min(m):
    M = m.size1
    N = m.size2
    tda = m.tda
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
            if _isnan(x):
                return x
    return min_

def gsl_matrix_minmax(m, min_out, max_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
            if x > max_:
                max_ = x
            if _isnan(x):
                min_out[0][min_out[1]] = x
                max_out[0][max_out[1]] = x
                return
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_

def gsl_matrix_max_index(m, imax_out, jmax_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    imax = 0
    jmax = 0
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x > max_:
                max_ = x
                imax = i
                jmax = j
            if _isnan(x):
                imax_out[0][imax_out[1]] = i
                jmax_out[0][jmax_out[1]] = j
                return
    imax_out[0][imax_out[1]] = imax
    jmax_out[0][jmax_out[1]] = jmax

def gsl_matrix_min_index(m, imin_out, jmin_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    imin = 0
    jmin = 0
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
                imin = i
                jmin = j
            if _isnan(x):
                imin_out[0][imin_out[1]] = i
                jmin_out[0][jmin_out[1]] = j
                return
    imin_out[0][imin_out[1]] = imin
    jmin_out[0][jmin_out[1]] = jmin

def gsl_matrix_minmax_index(m, imin_out, jmin_out, imax_out, jmax_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    imin = 0
    jmin = 0
    imax = 0
    jmax = 0
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
                imin = i
                jmin = j
            if x > max_:
                max_ = x
                imax = i
                jmax = j
            if _isnan(x):
                imin_out[0][imin_out[1]] = i
                jmin_out[0][jmin_out[1]] = j
                imax_out[0][imax_out[1]] = i
                jmax_out[0][jmax_out[1]] = j
                return
    imin_out[0][imin_out[1]] = imin
    jmin_out[0][jmin_out[1]] = jmin
    imax_out[0][imax_out[1]] = imax
    jmax_out[0][jmax_out[1]] = jmax

def gsl_matrix_int_max(m):
    M = m.size1
    N = m.size2
    tda = m.tda
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x > max_:
                max_ = x
    return max_

def gsl_matrix_int_min(m):
    M = m.size1
    N = m.size2
    tda = m.tda
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
    return min_

def gsl_matrix_int_minmax(m, min_out, max_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
            if x > max_:
                max_ = x
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_

def gsl_matrix_int_max_index(m, imax_out, jmax_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    imax = 0
    jmax = 0
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x > max_:
                max_ = x
                imax = i
                jmax = j
    imax_out[0][imax_out[1]] = imax
    jmax_out[0][jmax_out[1]] = jmax

def gsl_matrix_int_min_index(m, imin_out, jmin_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    imin = 0
    jmin = 0
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
                imin = i
                jmin = j
    imin_out[0][imin_out[1]] = imin
    jmin_out[0][jmin_out[1]] = jmin

def gsl_matrix_int_minmax_index(m, imin_out, jmin_out, imax_out, jmax_out):
    M = m.size1
    N = m.size2
    tda = m.tda
    imin = 0
    jmin = 0
    imax = 0
    jmax = 0
    max_ = m.data[0][m.data[1] + (0 * tda + 0)]
    min_ = m.data[0][m.data[1] + (0 * tda + 0)]
    for i in range(M):
        for j in range(N):
            x = m.data[0][m.data[1] + (i * tda + j)]
            if x < min_:
                min_ = x
                imin = i
                jmin = j
            if x > max_:
                max_ = x
                imax = i
                jmax = j
    imin_out[0][imin_out[1]] = imin
    jmin_out[0][jmin_out[1]] = jmin
    imax_out[0][imax_out[1]] = imax
    jmax_out[0][jmax_out[1]] = jmax
