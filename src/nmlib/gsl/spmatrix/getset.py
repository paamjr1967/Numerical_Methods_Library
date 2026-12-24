"""Translated from spmatrix/getset.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _pn

def gsl_spmatrix_complex_get(m, i, j):
    zero = [0.0, 0.0]
    if i >= m.size1:
        gsl_error('first index out of range', 4)
        return zero
    elif j >= m.size2:
        gsl_error('second index out of range', 4)
        return zero
    elif m.nz == 0:
        return zero
    else:
        if m.sptype == 0:
            ptr = tree_complex_find(m, i, j)
            x = (_t2 := _pn(ptr, 8, 0.0))[0][_t2[1]:_t2[1] + 2] if ptr is not None else list(zero)
            return x
        elif m.sptype == 1:
            mi = m.i
            mi_b, mi_o = mi or _N
            mp = m.p
            for p in range(mp[0][mp[1] + j], mp[0][mp[1] + (j + 1)]):
                if mi_b[mi_o + p] == i:
                    return m.data[0][m.data[1] + 2 * p:m.data[1] + 2 * p + 2]
        elif m.sptype == 2:
            mj = m.i
            mj_b, mj_o = mj or _N
            mp = m.p
            for p in range(mp[0][mp[1] + i], mp[0][mp[1] + (i + 1)]):
                if mj_b[mj_o + p] == j:
                    return m.data[0][m.data[1] + 2 * p:m.data[1] + 2 * p + 2]
        else:
            gsl_error('unknown sparse matrix type', 4)
            return zero
        return zero

def gsl_spmatrix_complex_set(m, i, j, x):
    if not m.sptype == 0:
        gsl_error('matrix not in COO representation', 4)
        return 4
    elif not m.spflags & 1 and (i >= m.size1 or j >= m.size2):
        gsl_error('indices out of range', 4)
        return 4
    elif m.spflags & 2:
        ptr = tree_complex_find(m, i, j)
        if ptr is None:
            gsl_error('attempt to add new matrix element to fixed sparsity pattern', 4)
            return 4
        else:
            (_t1 := _pn(ptr, 8, 0.0))[0][_t1[1]:_t1[1] + 2] = x
        return 0
    else:
        status = 0
        if m.nz >= m.nzmax:
            status = gsl_spmatrix_complex_realloc(2 * m.nzmax, m)
            if status:
                return status
        m.i[0][m.i[1] + m.nz] = i
        m.p[0][m.p[1] + m.nz] = j
        m.data[0][m.data[1] + 2 * m.nz] = x[0]
        m.data[0][m.data[1] + (2 * m.nz + 1)] = x[1]
        ptr = gsl_bst_insert((m.data[0], m.data[1] + 2 * m.nz), m.tree)
        if ptr is not None:
            (_t2 := _pn(ptr, 8, 0.0))[0][_t2[1]:_t2[1] + 2] = x
        else:
            if m.spflags & 1:
                m.size1 = m.size1 if m.size1 > i + 1 else i + 1
                m.size2 = m.size2 if m.size2 > j + 1 else j + 1
            m.nz += 1
        return status

def gsl_spmatrix_complex_ptr(m, i, j):
    if i >= m.size1:
        gsl_error('first index out of range', 4)
        return None
    elif j >= m.size2:
        gsl_error('second index out of range', 4)
        return None
    else:
        if m.sptype == 0:
            ptr = tree_complex_find(m, i, j)
            return _pn(ptr, 8, 0.0)
        elif m.sptype == 1:
            mi = m.i
            mi_b, mi_o = mi or _N
            mp = m.p
            for p in range(mp[0][mp[1] + j], mp[0][mp[1] + (j + 1)]):
                if mi_b[mi_o + p] == i:
                    return (m.data[0], m.data[1] + 2 * p)
        elif m.sptype == 2:
            mj = m.i
            mj_b, mj_o = mj or _N
            mp = m.p
            for p in range(mp[0][mp[1] + i], mp[0][mp[1] + (i + 1)]):
                if mj_b[mj_o + p] == j:
                    return (m.data[0], m.data[1] + 2 * p)
        else:
            gsl_error('unknown sparse matrix type', 4)
            return None
        return None

def tree_complex_find(m, i, j):
    w = m.tree
    lo = 0
    hi = len(w.items)
    o = m.data[1]
    q = 2
    while lo < hi:
        c = (lo + hi) // 2
        n = (w.items[c][1] - o) // q
        a = m.i[0][m.i[1] + n]
        b = m.p[0][m.p[1] + n]
        if (i, j) == (a, b):
            return w.items[c]
        if (i, j) < (a, b):
            hi = c
        else:
            lo = c + 1
    return None

def gsl_spmatrix_get(m, i, j):
    if i >= m.size1:
        gsl_error('first index out of range', 4)
        return 0.0
    elif j >= m.size2:
        gsl_error('second index out of range', 4)
        return 0.0
    elif m.nz == 0:
        return 0.0
    else:
        if m.sptype == 0:
            ptr = tree_find(m, i, j)
            x = (_t1 := _pn(ptr, 8, 0.0))[0][_t1[1]] if ptr is not None else 0.0
            return x
        elif m.sptype == 1:
            mi = m.i
            mi_b, mi_o = mi or _N
            mp = m.p
            for p in range(mp[0][mp[1] + j], mp[0][mp[1] + (j + 1)]):
                if mi_b[mi_o + p] == i:
                    return m.data[0][m.data[1] + p]
        elif m.sptype == 2:
            mj = m.i
            mj_b, mj_o = mj or _N
            mp = m.p
            for p in range(mp[0][mp[1] + i], mp[0][mp[1] + (i + 1)]):
                if mj_b[mj_o + p] == j:
                    return m.data[0][m.data[1] + p]
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 0.0
        return 0.0

def gsl_spmatrix_set(m, i, j, x):
    if not m.sptype == 0:
        gsl_error('matrix not in COO representation', 4)
        return 4
    elif not m.spflags & 1 and (i >= m.size1 or j >= m.size2):
        gsl_error('indices out of range', 4)
        return 4
    elif m.spflags & 2:
        ptr = tree_find(m, i, j)
        if ptr is None:
            gsl_error('attempt to add new matrix element to fixed sparsity pattern', 4)
            return 4
        else:
            (_t1 := _pn(ptr, 8, 0.0))[0][_t1[1]] = x
        return 0
    else:
        status = 0
        if m.nz >= m.nzmax:
            status = gsl_spmatrix_realloc(2 * m.nzmax, m)
            if status:
                return status
        m.i[0][m.i[1] + m.nz] = i
        m.p[0][m.p[1] + m.nz] = j
        m.data[0][m.data[1] + m.nz] = x
        ptr = gsl_bst_insert((m.data[0], m.data[1] + m.nz), m.tree)
        if ptr is not None:
            (_t2 := _pn(ptr, 8, 0.0))[0][_t2[1]] = x
        else:
            if m.spflags & 1:
                m.size1 = m.size1 if m.size1 > i + 1 else i + 1
                m.size2 = m.size2 if m.size2 > j + 1 else j + 1
            m.nz += 1
        return status

def gsl_spmatrix_ptr(m, i, j):
    if i >= m.size1:
        gsl_error('first index out of range', 4)
        return None
    elif j >= m.size2:
        gsl_error('second index out of range', 4)
        return None
    else:
        if m.sptype == 0:
            ptr = tree_find(m, i, j)
            return _pn(ptr, 8, 0.0)
        elif m.sptype == 1:
            mi = m.i
            mi_b, mi_o = mi or _N
            mp = m.p
            for p in range(mp[0][mp[1] + j], mp[0][mp[1] + (j + 1)]):
                if mi_b[mi_o + p] == i:
                    return (m.data[0], m.data[1] + p)
        elif m.sptype == 2:
            mj = m.i
            mj_b, mj_o = mj or _N
            mp = m.p
            for p in range(mp[0][mp[1] + i], mp[0][mp[1] + (i + 1)]):
                if mj_b[mj_o + p] == j:
                    return (m.data[0], m.data[1] + p)
        else:
            gsl_error('unknown sparse matrix type', 4)
            return None
        return None

def tree_find(m, i, j):
    w = m.tree
    lo = 0
    hi = len(w.items)
    o = m.data[1]
    q = 1
    while lo < hi:
        c = (lo + hi) // 2
        n = (w.items[c][1] - o) // q
        a = m.i[0][m.i[1] + n]
        b = m.p[0][m.p[1] + n]
        if (i, j) == (a, b):
            return w.items[c]
        if (i, j) < (a, b):
            hi = c
        else:
            lo = c + 1
    return None

def gsl_spmatrix_int_get(m, i, j):
    if i >= m.size1:
        gsl_error('first index out of range', 4)
        return 0
    elif j >= m.size2:
        gsl_error('second index out of range', 4)
        return 0
    elif m.nz == 0:
        return 0
    else:
        if m.sptype == 0:
            ptr = tree_int_find(m, i, j)
            x = (_t1 := _pn(ptr, 4, 0))[0][_t1[1]] if ptr is not None else 0
            return x
        elif m.sptype == 1:
            mi = m.i
            mi_b, mi_o = mi or _N
            mp = m.p
            for p in range(mp[0][mp[1] + j], mp[0][mp[1] + (j + 1)]):
                if mi_b[mi_o + p] == i:
                    return m.data[0][m.data[1] + p]
        elif m.sptype == 2:
            mj = m.i
            mj_b, mj_o = mj or _N
            mp = m.p
            for p in range(mp[0][mp[1] + i], mp[0][mp[1] + (i + 1)]):
                if mj_b[mj_o + p] == j:
                    return m.data[0][m.data[1] + p]
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 0
        return 0

def gsl_spmatrix_int_set(m, i, j, x):
    if not m.sptype == 0:
        gsl_error('matrix not in COO representation', 4)
        return 4
    elif not m.spflags & 1 and (i >= m.size1 or j >= m.size2):
        gsl_error('indices out of range', 4)
        return 4
    elif m.spflags & 2:
        ptr = tree_int_find(m, i, j)
        if ptr is None:
            gsl_error('attempt to add new matrix element to fixed sparsity pattern', 4)
            return 4
        else:
            (_t1 := _pn(ptr, 4, 0))[0][_t1[1]] = x
        return 0
    else:
        status = 0
        if m.nz >= m.nzmax:
            status = gsl_spmatrix_int_realloc(2 * m.nzmax, m)
            if status:
                return status
        m.i[0][m.i[1] + m.nz] = i
        m.p[0][m.p[1] + m.nz] = j
        m.data[0][m.data[1] + m.nz] = x
        ptr = gsl_bst_insert((m.data[0], m.data[1] + m.nz), m.tree)
        if ptr is not None:
            (_t2 := _pn(ptr, 4, 0))[0][_t2[1]] = x
        else:
            if m.spflags & 1:
                m.size1 = m.size1 if m.size1 > i + 1 else i + 1
                m.size2 = m.size2 if m.size2 > j + 1 else j + 1
            m.nz += 1
        return status

def gsl_spmatrix_int_ptr(m, i, j):
    if i >= m.size1:
        gsl_error('first index out of range', 4)
        return None
    elif j >= m.size2:
        gsl_error('second index out of range', 4)
        return None
    else:
        if m.sptype == 0:
            ptr = tree_int_find(m, i, j)
            return _pn(ptr, 4, 0)
        elif m.sptype == 1:
            mi = m.i
            mi_b, mi_o = mi or _N
            mp = m.p
            for p in range(mp[0][mp[1] + j], mp[0][mp[1] + (j + 1)]):
                if mi_b[mi_o + p] == i:
                    return (m.data[0], m.data[1] + p)
        elif m.sptype == 2:
            mj = m.i
            mj_b, mj_o = mj or _N
            mp = m.p
            for p in range(mp[0][mp[1] + i], mp[0][mp[1] + (i + 1)]):
                if mj_b[mj_o + p] == j:
                    return (m.data[0], m.data[1] + p)
        else:
            gsl_error('unknown sparse matrix type', 4)
            return None
        return None

def tree_int_find(m, i, j):
    w = m.tree
    lo = 0
    hi = len(w.items)
    o = m.data[1]
    q = 1
    while lo < hi:
        c = (lo + hi) // 2
        n = (w.items[c][1] - o) // q
        a = m.i[0][m.i[1] + n]
        b = m.p[0][m.p[1] + n]
        if (i, j) == (a, b):
            return w.items[c]
        if (i, j) < (a, b):
            hi = c
        else:
            lo = c + 1
    return None
from .._bst import gsl_bst_insert
from .._err import gsl_error
from ..spmatrix.init import gsl_spmatrix_complex_realloc, gsl_spmatrix_int_realloc, gsl_spmatrix_realloc
