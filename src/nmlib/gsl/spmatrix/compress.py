"""Translated from spmatrix/compress.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _binc, _un

def gsl_spmatrix_complex_csc(dest, src):
    if not src.sptype == 0:
        gsl_error('input matrix must be in COO format', 4)
        return 0
    elif not dest.sptype == 1:
        gsl_error('output matrix must be in CSC format', 4)
        return 0
    elif src.size1 != dest.size1 or src.size2 != dest.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        Tj = src.p
        Tj_b, Tj_o = Tj or _N
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_complex_realloc(src.nz, dest)
            if status:
                return status
        Cp = dest.p
        for n in range(dest.size2 + 1):
            Cp[0][Cp[1] + n] = 0
        for n in range(src.nz):
            Cp[0][Cp[1] + Tj_b[Tj_o + n]] += 1
        gsl_spmatrix_cumsum(dest.size2, Cp)
        w = _un(dest.work.work_void, 4, 0)
        for n in range(dest.size2):
            w[0][w[1] + n] = Cp[0][Cp[1] + n]
        for n in range(src.nz):
            k = _binc(w[0], w[1] + Tj_b[Tj_o + n], 1, 1)
            dest.i[0][dest.i[1] + k] = src.i[0][src.i[1] + n]
            for r in range(2):
                dest.data[0][dest.data[1] + (2 * k + r)] = src.data[0][src.data[1] + (2 * n + r)]
        dest.nz = src.nz
        return 0

def gsl_spmatrix_complex_compcol(src):
    return gsl_spmatrix_complex_ccs(src)

def gsl_spmatrix_complex_ccs(src):
    dest = gsl_spmatrix_complex_alloc_nzmax(src.size1, src.size2, src.nz, 1)
    gsl_spmatrix_complex_csc(dest, src)
    return dest

def gsl_spmatrix_complex_csr(dest, src):
    if not src.sptype == 0:
        gsl_error('input matrix must be in COO format', 4)
        return 4
    elif not dest.sptype == 2:
        gsl_error('output matrix must be in CSR format', 4)
        return 4
    elif src.size1 != dest.size1 or src.size2 != dest.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        Ti = src.i
        Ti_b, Ti_o = Ti or _N
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_complex_realloc(src.nz, dest)
            if status:
                return status
        Cp = dest.p
        for n in range(dest.size1 + 1):
            Cp[0][Cp[1] + n] = 0
        for n in range(src.nz):
            Cp[0][Cp[1] + Ti_b[Ti_o + n]] += 1
        gsl_spmatrix_cumsum(dest.size1, Cp)
        w = _un(dest.work.work_void, 4, 0)
        for n in range(dest.size1):
            w[0][w[1] + n] = Cp[0][Cp[1] + n]
        for n in range(src.nz):
            k = _binc(w[0], w[1] + Ti_b[Ti_o + n], 1, 1)
            dest.i[0][dest.i[1] + k] = src.p[0][src.p[1] + n]
            for r in range(2):
                dest.data[0][dest.data[1] + (2 * k + r)] = src.data[0][src.data[1] + (2 * n + r)]
        dest.nz = src.nz
        return 0

def gsl_spmatrix_complex_crs(src):
    dest = gsl_spmatrix_complex_alloc_nzmax(src.size1, src.size2, src.nz, 2)
    gsl_spmatrix_complex_csr(dest, src)
    return dest

def gsl_spmatrix_complex_compress(src, sptype):
    status = 0
    dest = gsl_spmatrix_complex_alloc_nzmax(src.size1, src.size2, src.nz, sptype)
    if dest is None:
        return None
    if sptype == 1:
        status = gsl_spmatrix_complex_csc(dest, src)
    elif sptype == 2:
        status = gsl_spmatrix_complex_csr(dest, src)
    elif sptype == 0:
        status = gsl_spmatrix_complex_memcpy(dest, src)
    else:
        status = 4
        gsl_error('unknown sparse matrix format', status)
        return None
    if status != 0:
        gsl_spmatrix_complex_free(dest)
        return None
    return dest

def gsl_spmatrix_csc(dest, src):
    if not src.sptype == 0:
        gsl_error('input matrix must be in COO format', 4)
        return 0
    elif not dest.sptype == 1:
        gsl_error('output matrix must be in CSC format', 4)
        return 0
    elif src.size1 != dest.size1 or src.size2 != dest.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        Tj = src.p
        Tj_b, Tj_o = Tj or _N
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_realloc(src.nz, dest)
            if status:
                return status
        Cp = dest.p
        for n in range(dest.size2 + 1):
            Cp[0][Cp[1] + n] = 0
        for n in range(src.nz):
            Cp[0][Cp[1] + Tj_b[Tj_o + n]] += 1
        gsl_spmatrix_cumsum(dest.size2, Cp)
        w = _un(dest.work.work_void, 4, 0)
        for n in range(dest.size2):
            w[0][w[1] + n] = Cp[0][Cp[1] + n]
        for n in range(src.nz):
            k = _binc(w[0], w[1] + Tj_b[Tj_o + n], 1, 1)
            dest.i[0][dest.i[1] + k] = src.i[0][src.i[1] + n]
            for r in range(1):
                dest.data[0][dest.data[1] + (k + r)] = src.data[0][src.data[1] + (n + r)]
        dest.nz = src.nz
        return 0

def gsl_spmatrix_compcol(src):
    return gsl_spmatrix_ccs(src)

def gsl_spmatrix_ccs(src):
    dest = gsl_spmatrix_alloc_nzmax(src.size1, src.size2, src.nz, 1)
    gsl_spmatrix_csc(dest, src)
    return dest

def gsl_spmatrix_csr(dest, src):
    if not src.sptype == 0:
        gsl_error('input matrix must be in COO format', 4)
        return 4
    elif not dest.sptype == 2:
        gsl_error('output matrix must be in CSR format', 4)
        return 4
    elif src.size1 != dest.size1 or src.size2 != dest.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        Ti = src.i
        Ti_b, Ti_o = Ti or _N
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_realloc(src.nz, dest)
            if status:
                return status
        Cp = dest.p
        for n in range(dest.size1 + 1):
            Cp[0][Cp[1] + n] = 0
        for n in range(src.nz):
            Cp[0][Cp[1] + Ti_b[Ti_o + n]] += 1
        gsl_spmatrix_cumsum(dest.size1, Cp)
        w = _un(dest.work.work_void, 4, 0)
        for n in range(dest.size1):
            w[0][w[1] + n] = Cp[0][Cp[1] + n]
        for n in range(src.nz):
            k = _binc(w[0], w[1] + Ti_b[Ti_o + n], 1, 1)
            dest.i[0][dest.i[1] + k] = src.p[0][src.p[1] + n]
            for r in range(1):
                dest.data[0][dest.data[1] + (k + r)] = src.data[0][src.data[1] + (n + r)]
        dest.nz = src.nz
        return 0

def gsl_spmatrix_crs(src):
    dest = gsl_spmatrix_alloc_nzmax(src.size1, src.size2, src.nz, 2)
    gsl_spmatrix_csr(dest, src)
    return dest

def gsl_spmatrix_compress(src, sptype):
    status = 0
    dest = gsl_spmatrix_alloc_nzmax(src.size1, src.size2, src.nz, sptype)
    if dest is None:
        return None
    if sptype == 1:
        status = gsl_spmatrix_csc(dest, src)
    elif sptype == 2:
        status = gsl_spmatrix_csr(dest, src)
    elif sptype == 0:
        status = gsl_spmatrix_memcpy(dest, src)
    else:
        status = 4
        gsl_error('unknown sparse matrix format', status)
        return None
    if status != 0:
        gsl_spmatrix_free(dest)
        return None
    return dest

def gsl_spmatrix_int_csc(dest, src):
    if not src.sptype == 0:
        gsl_error('input matrix must be in COO format', 4)
        return 0
    elif not dest.sptype == 1:
        gsl_error('output matrix must be in CSC format', 4)
        return 0
    elif src.size1 != dest.size1 or src.size2 != dest.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        Tj = src.p
        Tj_b, Tj_o = Tj or _N
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_int_realloc(src.nz, dest)
            if status:
                return status
        Cp = dest.p
        for n in range(dest.size2 + 1):
            Cp[0][Cp[1] + n] = 0
        for n in range(src.nz):
            Cp[0][Cp[1] + Tj_b[Tj_o + n]] += 1
        gsl_spmatrix_cumsum(dest.size2, Cp)
        w = _un(dest.work.work_void, 4, 0)
        for n in range(dest.size2):
            w[0][w[1] + n] = Cp[0][Cp[1] + n]
        for n in range(src.nz):
            k = _binc(w[0], w[1] + Tj_b[Tj_o + n], 1, 1)
            dest.i[0][dest.i[1] + k] = src.i[0][src.i[1] + n]
            for r in range(1):
                dest.data[0][dest.data[1] + (k + r)] = src.data[0][src.data[1] + (n + r)]
        dest.nz = src.nz
        return 0

def gsl_spmatrix_int_compcol(src):
    return gsl_spmatrix_int_ccs(src)

def gsl_spmatrix_int_ccs(src):
    dest = gsl_spmatrix_int_alloc_nzmax(src.size1, src.size2, src.nz, 1)
    gsl_spmatrix_int_csc(dest, src)
    return dest

def gsl_spmatrix_int_csr(dest, src):
    if not src.sptype == 0:
        gsl_error('input matrix must be in COO format', 4)
        return 4
    elif not dest.sptype == 2:
        gsl_error('output matrix must be in CSR format', 4)
        return 4
    elif src.size1 != dest.size1 or src.size2 != dest.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        Ti = src.i
        Ti_b, Ti_o = Ti or _N
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_int_realloc(src.nz, dest)
            if status:
                return status
        Cp = dest.p
        for n in range(dest.size1 + 1):
            Cp[0][Cp[1] + n] = 0
        for n in range(src.nz):
            Cp[0][Cp[1] + Ti_b[Ti_o + n]] += 1
        gsl_spmatrix_cumsum(dest.size1, Cp)
        w = _un(dest.work.work_void, 4, 0)
        for n in range(dest.size1):
            w[0][w[1] + n] = Cp[0][Cp[1] + n]
        for n in range(src.nz):
            k = _binc(w[0], w[1] + Ti_b[Ti_o + n], 1, 1)
            dest.i[0][dest.i[1] + k] = src.p[0][src.p[1] + n]
            for r in range(1):
                dest.data[0][dest.data[1] + (k + r)] = src.data[0][src.data[1] + (n + r)]
        dest.nz = src.nz
        return 0

def gsl_spmatrix_int_crs(src):
    dest = gsl_spmatrix_int_alloc_nzmax(src.size1, src.size2, src.nz, 2)
    gsl_spmatrix_int_csr(dest, src)
    return dest

def gsl_spmatrix_int_compress(src, sptype):
    status = 0
    dest = gsl_spmatrix_int_alloc_nzmax(src.size1, src.size2, src.nz, sptype)
    if dest is None:
        return None
    if sptype == 1:
        status = gsl_spmatrix_int_csc(dest, src)
    elif sptype == 2:
        status = gsl_spmatrix_int_csr(dest, src)
    elif sptype == 0:
        status = gsl_spmatrix_int_memcpy(dest, src)
    else:
        status = 4
        gsl_error('unknown sparse matrix format', status)
        return None
    if status != 0:
        gsl_spmatrix_int_free(dest)
        return None
    return dest
from .._err import gsl_error
from ..spmatrix.init import gsl_spmatrix_alloc_nzmax, gsl_spmatrix_complex_alloc_nzmax, gsl_spmatrix_complex_free, gsl_spmatrix_complex_realloc, gsl_spmatrix_free, gsl_spmatrix_int_alloc_nzmax, gsl_spmatrix_int_free, gsl_spmatrix_int_realloc, gsl_spmatrix_realloc
from ..spmatrix.copy import gsl_spmatrix_complex_memcpy, gsl_spmatrix_int_memcpy, gsl_spmatrix_memcpy
from ..spmatrix.util import gsl_spmatrix_cumsum
