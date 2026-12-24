"""Translated from spmatrix/copy.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""

def gsl_spmatrix_complex_memcpy(dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size1 or N != dest.size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    elif dest.sptype != src.sptype:
        gsl_error('cannot copy matrices of different storage formats', 4)
        return 4
    else:
        status = 0
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_complex_realloc(src.nz, dest)
            if status:
                return status
        if src.sptype == 0:
            n = 0
            while n < src.nz:
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
                for r in range(2):
                    dest.data[0][dest.data[1] + (2 * n + r)] = src.data[0][src.data[1] + (2 * n + r)]
                ptr = gsl_bst_insert((dest.data[0], dest.data[1] + 2 * n), dest.tree)
                if ptr is not None:
                    gsl_error('detected duplicate entry', 4)
                    return 4
                n += 1
        elif src.sptype == 1:
            for n in range(src.nz):
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                for r in range(2):
                    dest.data[0][dest.data[1] + (2 * n + r)] = src.data[0][src.data[1] + (2 * n + r)]
            for n in range(src.size2 + 1):
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
        elif src.sptype == 2:
            for n in range(src.nz):
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                for r in range(2):
                    dest.data[0][dest.data[1] + (2 * n + r)] = src.data[0][src.data[1] + (2 * n + r)]
            for n in range(src.size1 + 1):
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
        else:
            gsl_error('invalid matrix type for src', 4)
            return 4
        dest.nz = src.nz
        return status

def gsl_spmatrix_memcpy(dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size1 or N != dest.size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    elif dest.sptype != src.sptype:
        gsl_error('cannot copy matrices of different storage formats', 4)
        return 4
    else:
        status = 0
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_realloc(src.nz, dest)
            if status:
                return status
        if src.sptype == 0:
            n = 0
            while n < src.nz:
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
                ptr = gsl_bst_insert((dest.data[0], dest.data[1] + n), dest.tree)
                if ptr is not None:
                    gsl_error('detected duplicate entry', 4)
                    return 4
                n += 1
        elif src.sptype == 1:
            for n in range(src.nz):
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
            for n in range(src.size2 + 1):
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
        elif src.sptype == 2:
            for n in range(src.nz):
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
            for n in range(src.size1 + 1):
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
        else:
            gsl_error('invalid matrix type for src', 4)
            return 4
        dest.nz = src.nz
        return status

def gsl_spmatrix_int_memcpy(dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size1 or N != dest.size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    elif dest.sptype != src.sptype:
        gsl_error('cannot copy matrices of different storage formats', 4)
        return 4
    else:
        status = 0
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_int_realloc(src.nz, dest)
            if status:
                return status
        if src.sptype == 0:
            n = 0
            while n < src.nz:
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
                ptr = gsl_bst_insert((dest.data[0], dest.data[1] + n), dest.tree)
                if ptr is not None:
                    gsl_error('detected duplicate entry', 4)
                    return 4
                n += 1
        elif src.sptype == 1:
            for n in range(src.nz):
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
            for n in range(src.size2 + 1):
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
        elif src.sptype == 2:
            for n in range(src.nz):
                dest.i[0][dest.i[1] + n] = src.i[0][src.i[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
            for n in range(src.size1 + 1):
                dest.p[0][dest.p[1] + n] = src.p[0][src.p[1] + n]
        else:
            gsl_error('invalid matrix type for src', 4)
            return 4
        dest.nz = src.nz
        return status
from .._bst import gsl_bst_insert
from .._err import gsl_error
from ..spmatrix.init import gsl_spmatrix_complex_realloc, gsl_spmatrix_int_realloc, gsl_spmatrix_realloc
