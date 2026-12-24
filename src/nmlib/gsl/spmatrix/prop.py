"""Translated from spmatrix/prop.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _un

def gsl_spmatrix_complex_equal(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 0
    elif a.sptype != b.sptype:
        gsl_error('trying to compare different sparse matrix types', 4)
        return 0
    else:
        nz = a.nz
        if nz != b.nz:
            return 0
        if a.sptype == 0:
            for n in range(nz):
                bptr = gsl_spmatrix_complex_ptr(b, a.i[0][a.i[1] + n], a.p[0][a.p[1] + n])
                if bptr is None:
                    return 0
                for r in range(2):
                    if a.data[0][a.data[1] + (2 * n + r)] != bptr[0][bptr[1] + r]:
                        return 0
        elif a.sptype == 1:
            for n in range(nz):
                if a.i[0][a.i[1] + n] != b.i[0][b.i[1] + n]:
                    return 0
                for r in range(2):
                    if a.data[0][a.data[1] + (2 * n + r)] != b.data[0][b.data[1] + (2 * n + r)]:
                        return 0
            for n in range(a.size2 + 1):
                if a.p[0][a.p[1] + n] != b.p[0][b.p[1] + n]:
                    return 0
        elif a.sptype == 2:
            for n in range(nz):
                if a.i[0][a.i[1] + n] != b.i[0][b.i[1] + n]:
                    return 0
                for r in range(2):
                    if a.data[0][a.data[1] + (2 * n + r)] != b.data[0][b.data[1] + (2 * n + r)]:
                        return 0
            for n in range(a.size1 + 1):
                if a.p[0][a.p[1] + n] != b.p[0][b.p[1] + n]:
                    return 0
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 0
        return 1

def gsl_spmatrix_equal(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 0
    elif a.sptype != b.sptype:
        gsl_error('trying to compare different sparse matrix types', 4)
        return 0
    else:
        nz = a.nz
        if nz != b.nz:
            return 0
        if a.sptype == 0:
            for n in range(nz):
                bptr = gsl_spmatrix_ptr(b, a.i[0][a.i[1] + n], a.p[0][a.p[1] + n])
                if bptr is None:
                    return 0
                for r in range(1):
                    if a.data[0][a.data[1] + (n + r)] != bptr[0][bptr[1] + r]:
                        return 0
        elif a.sptype == 1:
            for n in range(nz):
                if a.i[0][a.i[1] + n] != b.i[0][b.i[1] + n]:
                    return 0
                for r in range(1):
                    if a.data[0][a.data[1] + (n + r)] != b.data[0][b.data[1] + (n + r)]:
                        return 0
            for n in range(a.size2 + 1):
                if a.p[0][a.p[1] + n] != b.p[0][b.p[1] + n]:
                    return 0
        elif a.sptype == 2:
            for n in range(nz):
                if a.i[0][a.i[1] + n] != b.i[0][b.i[1] + n]:
                    return 0
                for r in range(1):
                    if a.data[0][a.data[1] + (n + r)] != b.data[0][b.data[1] + (n + r)]:
                        return 0
            for n in range(a.size1 + 1):
                if a.p[0][a.p[1] + n] != b.p[0][b.p[1] + n]:
                    return 0
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 0
        return 1

def gsl_spmatrix_norm1(A):
    N = A.size2
    value = 0.0
    if A.nz == 0:
        return 0.0
    elif A.sptype == 1:
        Ap = A.p
        Ad = A.data
        for j in range(N):
            sum = 0.0
            for p in range(Ap[0][Ap[1] + j], Ap[0][Ap[1] + (j + 1)]):
                sum += Ad[0][Ad[1] + p] if Ad[0][Ad[1] + p] >= 0.0 else -Ad[0][Ad[1] + p]
            if sum > value:
                value = sum
    else:
        colsum = _un(A.work.work_void, 8, 0.0)
        colsum_b, colsum_o = colsum or _N
        Ad = A.data
        for j in range(N):
            colsum_b[colsum_o + j] = 0.0
        if A.sptype == 0:
            Ap = A.p
            for j in range(A.nz):
                colsum_b[colsum_o + Ap[0][Ap[1] + j]] += Ad[0][Ad[1] + j] if Ad[0][Ad[1] + j] >= 0.0 else -Ad[0][Ad[1] + j]
        elif A.sptype == 2:
            Aj = A.i
            Aj_b, Aj_o = Aj or _N
            for j in range(A.nz):
                colsum_b[colsum_o + Aj_b[Aj_o + j]] += Ad[0][Ad[1] + j] if Ad[0][Ad[1] + j] >= 0.0 else -Ad[0][Ad[1] + j]
        for j in range(N):
            if colsum_b[colsum_o + j] > value:
                value = colsum_b[colsum_o + j]
    return value

def gsl_spmatrix_int_equal(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 0
    elif a.sptype != b.sptype:
        gsl_error('trying to compare different sparse matrix types', 4)
        return 0
    else:
        nz = a.nz
        if nz != b.nz:
            return 0
        if a.sptype == 0:
            for n in range(nz):
                bptr = gsl_spmatrix_int_ptr(b, a.i[0][a.i[1] + n], a.p[0][a.p[1] + n])
                if bptr is None:
                    return 0
                for r in range(1):
                    if a.data[0][a.data[1] + (n + r)] != bptr[0][bptr[1] + r]:
                        return 0
        elif a.sptype == 1:
            for n in range(nz):
                if a.i[0][a.i[1] + n] != b.i[0][b.i[1] + n]:
                    return 0
                for r in range(1):
                    if a.data[0][a.data[1] + (n + r)] != b.data[0][b.data[1] + (n + r)]:
                        return 0
            for n in range(a.size2 + 1):
                if a.p[0][a.p[1] + n] != b.p[0][b.p[1] + n]:
                    return 0
        elif a.sptype == 2:
            for n in range(nz):
                if a.i[0][a.i[1] + n] != b.i[0][b.i[1] + n]:
                    return 0
                for r in range(1):
                    if a.data[0][a.data[1] + (n + r)] != b.data[0][b.data[1] + (n + r)]:
                        return 0
            for n in range(a.size1 + 1):
                if a.p[0][a.p[1] + n] != b.p[0][b.p[1] + n]:
                    return 0
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 0
        return 1

def gsl_spmatrix_int_norm1(A):
    N = A.size2
    value = 0
    if A.nz == 0:
        return 0
    elif A.sptype == 1:
        Ap = A.p
        Ad = A.data
        for j in range(N):
            sum = 0
            for p in range(Ap[0][Ap[1] + j], Ap[0][Ap[1] + (j + 1)]):
                sum += Ad[0][Ad[1] + p] if Ad[0][Ad[1] + p] >= 0 else -Ad[0][Ad[1] + p]
            if sum > value:
                value = sum
    else:
        colsum = _un(A.work.work_void, 4, 0)
        colsum_b, colsum_o = colsum or _N
        Ad = A.data
        for j in range(N):
            colsum_b[colsum_o + j] = 0
        if A.sptype == 0:
            Ap = A.p
            for j in range(A.nz):
                colsum_b[colsum_o + Ap[0][Ap[1] + j]] += Ad[0][Ad[1] + j] if Ad[0][Ad[1] + j] >= 0 else -Ad[0][Ad[1] + j]
        elif A.sptype == 2:
            Aj = A.i
            Aj_b, Aj_o = Aj or _N
            for j in range(A.nz):
                colsum_b[colsum_o + Aj_b[Aj_o + j]] += Ad[0][Ad[1] + j] if Ad[0][Ad[1] + j] >= 0 else -Ad[0][Ad[1] + j]
        for j in range(N):
            if colsum_b[colsum_o + j] > value:
                value = colsum_b[colsum_o + j]
    return value
from .._err import gsl_error
from ..spmatrix.getset import gsl_spmatrix_complex_ptr, gsl_spmatrix_int_ptr, gsl_spmatrix_ptr
