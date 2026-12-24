"""Translated from spmatrix/init.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem, _cptr, _floor, _int, _peq, _pn, _ps, _realloc
from .._bst import gsl_bst_allocator, gsl_bst_trav
from .._types import gsl_spmatrix, gsl_spmatrix_complex, gsl_spmatrix_int, gsl_spmatrix_pool_node

def gsl_spmatrix_complex_alloc(n1, n2):
    density = 0.1
    nzmax = _int(_floor(n1 * n2 * density))
    if nzmax == 0:
        nzmax = 10
    return gsl_spmatrix_complex_alloc_nzmax(n1, n2, nzmax, 0)

def gsl_spmatrix_complex_alloc_nzmax(n1, n2, nzmax, sptype):
    if n1 == 0:
        gsl_error('matrix dimension n1 must be positive integer', 4)
        return None
    elif n2 == 0:
        gsl_error('matrix dimension n2 must be positive integer', 4)
        return None
    m = gsl_spmatrix_complex()
    if not m is not None:
        gsl_error('failed to allocate space for spmatrix struct', 8)
        return None
    m.size1 = n1
    m.size2 = n2
    m.nz = 0
    m.nzmax = nzmax if nzmax > 1 else 1
    m.sptype = sptype
    if n1 == 1 and n2 == 1:
        m.spflags = 1
    else:
        m.spflags = 0
    m.i = ([0] * m.nzmax, 0)
    if not m.i is not None:
        gsl_spmatrix_complex_free(m)
        gsl_error('failed to allocate space for row indices', 8)
        return None
    m.work.work_void = _Mem((n1 if n1 > n2 else n2) * 2 * 8)
    if not m.work.work_void is not None:
        gsl_spmatrix_complex_free(m)
        gsl_error('failed to allocate space for work', 8)
        return None
    if sptype == 0:
        m.tree = gsl_bst_alloc(gsl_bst_avl, spmatrix_complex_allocator, compare_complex_func, m)
        if not m.tree is not None:
            gsl_spmatrix_complex_free(m)
            gsl_error('failed to allocate space for binary tree', 8)
            return None
        m.node_size = gsl_bst_node_size(m.tree)
        spmatrix_complex_pool_init(m)
        m.p = ([0] * m.nzmax, 0)
        if not m.p is not None:
            gsl_spmatrix_complex_free(m)
            gsl_error('failed to allocate space for column indices', 8)
            return None
    elif sptype == 1:
        m.p = ([0] * (n2 + 1), 0)
        if not m.p is not None:
            gsl_spmatrix_complex_free(m)
            gsl_error('failed to allocate space for column pointers', 8)
            return None
    elif sptype == 2:
        m.p = ([0] * (n1 + 1), 0)
        if not m.p is not None:
            gsl_spmatrix_complex_free(m)
            gsl_error('failed to allocate space for row pointers', 8)
            return None
    m.data = ([0.0] * (m.nzmax * 2), 0)
    if not m.data is not None:
        gsl_spmatrix_complex_free(m)
        gsl_error('failed to allocate space for data', 8)
        return None
    return m

def gsl_spmatrix_complex_free(m):
    if m.tree is not None:
        gsl_bst_free(m.tree)
    spmatrix_complex_pool_free(m)

def gsl_spmatrix_complex_realloc(nzmax, m):
    status = 0
    if nzmax < m.nz:
        gsl_error('new nzmax is less than current nz', 4)
        return 4
    ptr = _realloc(m.i, nzmax, 0)
    if not ptr is not None:
        gsl_error('failed to allocate space for row indices', 8)
        return 8
    m.i = _pn(ptr, 4, 0)
    if m.sptype == 0:
        ptr = _realloc(m.p, nzmax, 0)
        if not ptr is not None:
            gsl_error('failed to allocate space for column indices', 8)
            return 8
        m.p = _pn(ptr, 4, 0)
    ptr_atomic = _realloc(m.data, nzmax * 2, 0.0)
    if not ptr_atomic is not None:
        gsl_error('failed to allocate space for data', 8)
        return 8
    if m.sptype == 0:
        nnew = nzmax - m.nz & 18446744073709551615
        if not _peq(ptr_atomic, m.data):
            trav = gsl_bst_trav()
            ptr = gsl_bst_trav_first(trav, m.tree)
            while ptr is not None:
                q = _pn(ptr, 8, 0.0)
                idx = q[1] - m.data[1] & 18446744073709551615
                gsl_bst_trav_replace(trav, (ptr_atomic[0], ptr_atomic[1] + idx))
                ptr = gsl_bst_trav_next(trav)
        node = gsl_spmatrix_pool_node()
        if not node is not None:
            gsl_error('failed to allocate space for memory pool node', 8)
            return 8
        node.block_ptr = _Mem(nnew * m.node_size)
        if not node.block_ptr is not None:
            gsl_error('failed to allocate space for memory pool block', 8)
            return 8
        node.free_slot = node.block_ptr
        node.next = m.pool
        m.pool = node
    m.data = ptr_atomic
    m.nzmax = nzmax
    return status

def gsl_spmatrix_complex_nnz(m):
    return m.nz

def gsl_spmatrix_complex_type(m):
    if m.sptype == 0:
        return 'COO'
    elif m.sptype == 2:
        return 'CSR'
    elif m.sptype == 1:
        return 'CSC'
    else:
        return 'unknown'

def gsl_spmatrix_complex_set_zero(m):
    m.nz = 0
    if m.tree is not None:
        gsl_bst_empty(m.tree)
        spmatrix_complex_pool_free(m)
        spmatrix_complex_pool_init(m)
    return 0

def gsl_spmatrix_complex_tree_rebuild(m):
    if not m.sptype == 0:
        gsl_error('matrix must be in COO format', 4)
        return 4
    else:
        gsl_bst_empty(m.tree)
        spmatrix_complex_pool_free(m)
        spmatrix_complex_pool_init(m)
        n = 0
        while n < m.nz:
            ptr = gsl_bst_insert((m.data[0], m.data[1] + 2 * n), m.tree)
            if ptr is not None:
                gsl_error('detected duplicate entry', 4)
                return 4
            n += 1
        return 0

def compare_complex_func(pa, pb, param):
    m = _ps(param, gsl_spmatrix_complex)
    idxa = _pn(pa, 8, 0.0)[1] - m.data[1] >> 1 & 18446744073709551615
    idxb = _pn(pb, 8, 0.0)[1] - m.data[1] >> 1 & 18446744073709551615
    return -1 if m.i[0][m.i[1] + idxa] < m.i[0][m.i[1] + idxb] else 1 if m.i[0][m.i[1] + idxa] > m.i[0][m.i[1] + idxb] else -1 if m.p[0][m.p[1] + idxa] < m.p[0][m.p[1] + idxb] else m.p[0][m.p[1] + idxa] > m.p[0][m.p[1] + idxb]

def spmatrix_complex_pool_init(m):
    m.pool = gsl_spmatrix_pool_node()
    if m.pool is None:
        gsl_error('failed to allocate space for memory pool', 8)
        return 8
    m.pool.block_ptr = _Mem(m.nzmax * m.node_size)
    if m.pool.block_ptr is None:
        gsl_error('failed to allocate space for memory block', 8)
        return 8
    m.pool.next = None
    m.pool.free_slot = m.pool.block_ptr
    return 0

def spmatrix_complex_pool_free(m):
    while m.pool is not None:
        next = m.pool.next
        m.pool = next
    return 0

def spmatrix_complex_malloc(size, params):
    m = _ps(params, gsl_spmatrix_complex)
    pool = m.pool
    ptr = pool.free_slot
    pool.free_slot = _cptr(pool.free_slot, size)
    return ptr

def spmatrix_complex_free(block, params):
    pass

def gsl_spmatrix_alloc(n1, n2):
    density = 0.1
    nzmax = _int(_floor(n1 * n2 * density))
    if nzmax == 0:
        nzmax = 10
    return gsl_spmatrix_alloc_nzmax(n1, n2, nzmax, 0)

def gsl_spmatrix_alloc_nzmax(n1, n2, nzmax, sptype):
    if n1 == 0:
        gsl_error('matrix dimension n1 must be positive integer', 4)
        return None
    elif n2 == 0:
        gsl_error('matrix dimension n2 must be positive integer', 4)
        return None
    m = gsl_spmatrix()
    if not m is not None:
        gsl_error('failed to allocate space for spmatrix struct', 8)
        return None
    m.size1 = n1
    m.size2 = n2
    m.nz = 0
    m.nzmax = nzmax if nzmax > 1 else 1
    m.sptype = sptype
    if n1 == 1 and n2 == 1:
        m.spflags = 1
    else:
        m.spflags = 0
    m.i = ([0] * m.nzmax, 0)
    if not m.i is not None:
        gsl_spmatrix_free(m)
        gsl_error('failed to allocate space for row indices', 8)
        return None
    m.work.work_void = _Mem((n1 if n1 > n2 else n2) * 8)
    if not m.work.work_void is not None:
        gsl_spmatrix_free(m)
        gsl_error('failed to allocate space for work', 8)
        return None
    if sptype == 0:
        m.tree = gsl_bst_alloc(gsl_bst_avl, spmatrix_allocator, compare_func, m)
        if not m.tree is not None:
            gsl_spmatrix_free(m)
            gsl_error('failed to allocate space for binary tree', 8)
            return None
        m.node_size = gsl_bst_node_size(m.tree)
        spmatrix_pool_init(m)
        m.p = ([0] * m.nzmax, 0)
        if not m.p is not None:
            gsl_spmatrix_free(m)
            gsl_error('failed to allocate space for column indices', 8)
            return None
    elif sptype == 1:
        m.p = ([0] * (n2 + 1), 0)
        if not m.p is not None:
            gsl_spmatrix_free(m)
            gsl_error('failed to allocate space for column pointers', 8)
            return None
    elif sptype == 2:
        m.p = ([0] * (n1 + 1), 0)
        if not m.p is not None:
            gsl_spmatrix_free(m)
            gsl_error('failed to allocate space for row pointers', 8)
            return None
    m.data = ([0.0] * (m.nzmax * 1), 0)
    if not m.data is not None:
        gsl_spmatrix_free(m)
        gsl_error('failed to allocate space for data', 8)
        return None
    return m

def gsl_spmatrix_free(m):
    if m.tree is not None:
        gsl_bst_free(m.tree)
    spmatrix_pool_free(m)

def gsl_spmatrix_realloc(nzmax, m):
    status = 0
    if nzmax < m.nz:
        gsl_error('new nzmax is less than current nz', 4)
        return 4
    ptr = _realloc(m.i, nzmax, 0)
    if not ptr is not None:
        gsl_error('failed to allocate space for row indices', 8)
        return 8
    m.i = _pn(ptr, 4, 0)
    if m.sptype == 0:
        ptr = _realloc(m.p, nzmax, 0)
        if not ptr is not None:
            gsl_error('failed to allocate space for column indices', 8)
            return 8
        m.p = _pn(ptr, 4, 0)
    ptr_atomic = _realloc(m.data, nzmax * 1, 0.0)
    if not ptr_atomic is not None:
        gsl_error('failed to allocate space for data', 8)
        return 8
    if m.sptype == 0:
        nnew = nzmax - m.nz & 18446744073709551615
        if not _peq(ptr_atomic, m.data):
            trav = gsl_bst_trav()
            ptr = gsl_bst_trav_first(trav, m.tree)
            while ptr is not None:
                q = _pn(ptr, 8, 0.0)
                idx = q[1] - m.data[1] & 18446744073709551615
                gsl_bst_trav_replace(trav, (ptr_atomic[0], ptr_atomic[1] + idx))
                ptr = gsl_bst_trav_next(trav)
        node = gsl_spmatrix_pool_node()
        if not node is not None:
            gsl_error('failed to allocate space for memory pool node', 8)
            return 8
        node.block_ptr = _Mem(nnew * m.node_size)
        if not node.block_ptr is not None:
            gsl_error('failed to allocate space for memory pool block', 8)
            return 8
        node.free_slot = node.block_ptr
        node.next = m.pool
        m.pool = node
    m.data = ptr_atomic
    m.nzmax = nzmax
    return status

def gsl_spmatrix_nnz(m):
    return m.nz

def gsl_spmatrix_type(m):
    if m.sptype == 0:
        return 'COO'
    elif m.sptype == 2:
        return 'CSR'
    elif m.sptype == 1:
        return 'CSC'
    else:
        return 'unknown'

def gsl_spmatrix_set_zero(m):
    m.nz = 0
    if m.tree is not None:
        gsl_bst_empty(m.tree)
        spmatrix_pool_free(m)
        spmatrix_pool_init(m)
    return 0

def gsl_spmatrix_tree_rebuild(m):
    if not m.sptype == 0:
        gsl_error('matrix must be in COO format', 4)
        return 4
    else:
        gsl_bst_empty(m.tree)
        spmatrix_pool_free(m)
        spmatrix_pool_init(m)
        n = 0
        while n < m.nz:
            ptr = gsl_bst_insert((m.data[0], m.data[1] + n), m.tree)
            if ptr is not None:
                gsl_error('detected duplicate entry', 4)
                return 4
            n += 1
        return 0

def compare_func(pa, pb, param):
    m = _ps(param, gsl_spmatrix)
    idxa = _pn(pa, 8, 0.0)[1] - m.data[1] & 18446744073709551615
    idxb = _pn(pb, 8, 0.0)[1] - m.data[1] & 18446744073709551615
    return -1 if m.i[0][m.i[1] + idxa] < m.i[0][m.i[1] + idxb] else 1 if m.i[0][m.i[1] + idxa] > m.i[0][m.i[1] + idxb] else -1 if m.p[0][m.p[1] + idxa] < m.p[0][m.p[1] + idxb] else m.p[0][m.p[1] + idxa] > m.p[0][m.p[1] + idxb]

def spmatrix_pool_init(m):
    m.pool = gsl_spmatrix_pool_node()
    if m.pool is None:
        gsl_error('failed to allocate space for memory pool', 8)
        return 8
    m.pool.block_ptr = _Mem(m.nzmax * m.node_size)
    if m.pool.block_ptr is None:
        gsl_error('failed to allocate space for memory block', 8)
        return 8
    m.pool.next = None
    m.pool.free_slot = m.pool.block_ptr
    return 0

def spmatrix_pool_free(m):
    while m.pool is not None:
        next = m.pool.next
        m.pool = next
    return 0

def spmatrix_malloc(size, params):
    m = _ps(params, gsl_spmatrix)
    pool = m.pool
    ptr = pool.free_slot
    pool.free_slot = _cptr(pool.free_slot, size)
    return ptr

def spmatrix_free(block, params):
    pass

def gsl_spmatrix_int_alloc(n1, n2):
    density = 0.1
    nzmax = _int(_floor(n1 * n2 * density))
    if nzmax == 0:
        nzmax = 10
    return gsl_spmatrix_int_alloc_nzmax(n1, n2, nzmax, 0)

def gsl_spmatrix_int_alloc_nzmax(n1, n2, nzmax, sptype):
    if n1 == 0:
        gsl_error('matrix dimension n1 must be positive integer', 4)
        return None
    elif n2 == 0:
        gsl_error('matrix dimension n2 must be positive integer', 4)
        return None
    m = gsl_spmatrix_int()
    if not m is not None:
        gsl_error('failed to allocate space for spmatrix struct', 8)
        return None
    m.size1 = n1
    m.size2 = n2
    m.nz = 0
    m.nzmax = nzmax if nzmax > 1 else 1
    m.sptype = sptype
    if n1 == 1 and n2 == 1:
        m.spflags = 1
    else:
        m.spflags = 0
    m.i = ([0] * m.nzmax, 0)
    if not m.i is not None:
        gsl_spmatrix_int_free(m)
        gsl_error('failed to allocate space for row indices', 8)
        return None
    m.work.work_void = _Mem((n1 if n1 > n2 else n2) * 4)
    if not m.work.work_void is not None:
        gsl_spmatrix_int_free(m)
        gsl_error('failed to allocate space for work', 8)
        return None
    if sptype == 0:
        m.tree = gsl_bst_alloc(gsl_bst_avl, spmatrix_int_allocator, compare_int_func, m)
        if not m.tree is not None:
            gsl_spmatrix_int_free(m)
            gsl_error('failed to allocate space for binary tree', 8)
            return None
        m.node_size = gsl_bst_node_size(m.tree)
        spmatrix_int_pool_init(m)
        m.p = ([0] * m.nzmax, 0)
        if not m.p is not None:
            gsl_spmatrix_int_free(m)
            gsl_error('failed to allocate space for column indices', 8)
            return None
    elif sptype == 1:
        m.p = ([0] * (n2 + 1), 0)
        if not m.p is not None:
            gsl_spmatrix_int_free(m)
            gsl_error('failed to allocate space for column pointers', 8)
            return None
    elif sptype == 2:
        m.p = ([0] * (n1 + 1), 0)
        if not m.p is not None:
            gsl_spmatrix_int_free(m)
            gsl_error('failed to allocate space for row pointers', 8)
            return None
    m.data = ([0] * (m.nzmax * 1), 0)
    if not m.data is not None:
        gsl_spmatrix_int_free(m)
        gsl_error('failed to allocate space for data', 8)
        return None
    return m

def gsl_spmatrix_int_free(m):
    if m.tree is not None:
        gsl_bst_free(m.tree)
    spmatrix_int_pool_free(m)

def gsl_spmatrix_int_realloc(nzmax, m):
    status = 0
    if nzmax < m.nz:
        gsl_error('new nzmax is less than current nz', 4)
        return 4
    ptr = _realloc(m.i, nzmax, 0)
    if not ptr is not None:
        gsl_error('failed to allocate space for row indices', 8)
        return 8
    m.i = _pn(ptr, 4, 0)
    if m.sptype == 0:
        ptr = _realloc(m.p, nzmax, 0)
        if not ptr is not None:
            gsl_error('failed to allocate space for column indices', 8)
            return 8
        m.p = _pn(ptr, 4, 0)
    ptr_atomic = _realloc(m.data, nzmax * 1, 0)
    if not ptr_atomic is not None:
        gsl_error('failed to allocate space for data', 8)
        return 8
    if m.sptype == 0:
        nnew = nzmax - m.nz & 18446744073709551615
        if not _peq(ptr_atomic, m.data):
            trav = gsl_bst_trav()
            ptr = gsl_bst_trav_first(trav, m.tree)
            while ptr is not None:
                q = _pn(ptr, 4, 0)
                idx = q[1] - m.data[1] & 18446744073709551615
                gsl_bst_trav_replace(trav, (ptr_atomic[0], ptr_atomic[1] + idx))
                ptr = gsl_bst_trav_next(trav)
        node = gsl_spmatrix_pool_node()
        if not node is not None:
            gsl_error('failed to allocate space for memory pool node', 8)
            return 8
        node.block_ptr = _Mem(nnew * m.node_size)
        if not node.block_ptr is not None:
            gsl_error('failed to allocate space for memory pool block', 8)
            return 8
        node.free_slot = node.block_ptr
        node.next = m.pool
        m.pool = node
    m.data = ptr_atomic
    m.nzmax = nzmax
    return status

def gsl_spmatrix_int_nnz(m):
    return m.nz

def gsl_spmatrix_int_type(m):
    if m.sptype == 0:
        return 'COO'
    elif m.sptype == 2:
        return 'CSR'
    elif m.sptype == 1:
        return 'CSC'
    else:
        return 'unknown'

def gsl_spmatrix_int_set_zero(m):
    m.nz = 0
    if m.tree is not None:
        gsl_bst_empty(m.tree)
        spmatrix_int_pool_free(m)
        spmatrix_int_pool_init(m)
    return 0

def gsl_spmatrix_int_tree_rebuild(m):
    if not m.sptype == 0:
        gsl_error('matrix must be in COO format', 4)
        return 4
    else:
        gsl_bst_empty(m.tree)
        spmatrix_int_pool_free(m)
        spmatrix_int_pool_init(m)
        n = 0
        while n < m.nz:
            ptr = gsl_bst_insert((m.data[0], m.data[1] + n), m.tree)
            if ptr is not None:
                gsl_error('detected duplicate entry', 4)
                return 4
            n += 1
        return 0

def compare_int_func(pa, pb, param):
    m = _ps(param, gsl_spmatrix_int)
    idxa = _pn(pa, 4, 0)[1] - m.data[1] & 18446744073709551615
    idxb = _pn(pb, 4, 0)[1] - m.data[1] & 18446744073709551615
    return -1 if m.i[0][m.i[1] + idxa] < m.i[0][m.i[1] + idxb] else 1 if m.i[0][m.i[1] + idxa] > m.i[0][m.i[1] + idxb] else -1 if m.p[0][m.p[1] + idxa] < m.p[0][m.p[1] + idxb] else m.p[0][m.p[1] + idxa] > m.p[0][m.p[1] + idxb]

def spmatrix_int_pool_init(m):
    m.pool = gsl_spmatrix_pool_node()
    if m.pool is None:
        gsl_error('failed to allocate space for memory pool', 8)
        return 8
    m.pool.block_ptr = _Mem(m.nzmax * m.node_size)
    if m.pool.block_ptr is None:
        gsl_error('failed to allocate space for memory block', 8)
        return 8
    m.pool.next = None
    m.pool.free_slot = m.pool.block_ptr
    return 0

def spmatrix_int_pool_free(m):
    while m.pool is not None:
        next = m.pool.next
        m.pool = next
    return 0

def spmatrix_int_malloc(size, params):
    m = _ps(params, gsl_spmatrix_int)
    pool = m.pool
    ptr = pool.free_slot
    pool.free_slot = _cptr(pool.free_slot, size)
    return ptr

def spmatrix_int_free(block, params):
    pass
spmatrix_complex_allocator = gsl_bst_allocator(spmatrix_complex_malloc, spmatrix_complex_free)
spmatrix_allocator = gsl_bst_allocator(spmatrix_malloc, spmatrix_free)
spmatrix_int_allocator = gsl_bst_allocator(spmatrix_int_malloc, spmatrix_int_free)
from .._bst import gsl_bst_alloc, gsl_bst_avl, gsl_bst_empty, gsl_bst_free, gsl_bst_insert, gsl_bst_node_size, gsl_bst_trav_first, gsl_bst_trav_next, gsl_bst_trav_replace
from .._err import gsl_error
