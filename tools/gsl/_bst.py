"""Search trees of the GNU Scientific Library 2.9 interface, kept as an ordered list.

The original stores its items in AVL or red-black trees; the results of every call are the same here.
GNU General Public License, version 3 or later."""
from ._rt import _Struct
class gsl_bst_workspace(_Struct):
    __slots__ = ('type', 'cmp', 'params', 'items')
    def __init__(self, type=None, cmp=None, params=None): self.type = type; self.cmp = cmp; self.params = params; self.items = []
class gsl_bst_trav(_Struct):
    __slots__ = ('w', 'k')
    def __init__(self): self.w = None; self.k = -1
    def copy(self): t = gsl_bst_trav(); t.w = self.w; t.k = self.k; return t
gsl_bst_avl = 'AVL'; gsl_bst_rb = 'red-black'
def gsl_bst_alloc(T, allocator, compare, params): return gsl_bst_workspace(T, compare, params)
def gsl_bst_free(w): pass
def gsl_bst_empty(w): w.items = []; return 0
def _pos(item, w):
    lo = 0; hi = len(w.items); f = w.cmp; q = w.params
    while lo < hi:
        m = (lo + hi)//2; c = f(item, w.items[m], q)
        if c == 0: return m, True
        if c < 0: hi = m
        else: lo = m + 1
    return lo, False
def gsl_bst_insert(item, w):
    """None when the item is new, otherwise the equal item that is already stored"""
    k, found = _pos(item, w)
    if found: return w.items[k]
    w.items.insert(k, item); return None
def gsl_bst_find(item, w):
    k, found = _pos(item, w); return w.items[k] if found else None
def gsl_bst_remove(item, w):
    k, found = _pos(item, w); return w.items.pop(k) if found else None
def gsl_bst_nodes(w): return len(w.items)
def gsl_bst_node_size(w): return 40
def gsl_bst_name(w): return w.type
def gsl_bst_trav_init(t, w): t.w = w; t.k = -1; return 0
def gsl_bst_trav_cur(t): return t.w.items[t.k] if 0 <= t.k < len(t.w.items) else None
def gsl_bst_trav_first(t, w): t.w = w; t.k = 0; return gsl_bst_trav_cur(t)
def gsl_bst_trav_last(t, w): t.w = w; t.k = len(w.items) - 1; return gsl_bst_trav_cur(t)
def gsl_bst_trav_find(item, t, w):
    k, found = _pos(item, w); t.w = w; t.k = k if found else -1; return gsl_bst_trav_cur(t)
def gsl_bst_trav_insert(item, t, w):
    k, found = _pos(item, w)
    if not found: w.items.insert(k, item)
    t.w = w; t.k = k; return w.items[k]
def gsl_bst_trav_copy(d, s): d._set(s); return gsl_bst_trav_cur(d)
def gsl_bst_trav_next(t): t.k = t.k + 1 if t.k < len(t.w.items) else 0; return gsl_bst_trav_cur(t)
def gsl_bst_trav_prev(t): t.k = t.k - 1 if t.k >= 0 else len(t.w.items) - 1; return gsl_bst_trav_cur(t)
def gsl_bst_trav_replace(t, item): o = t.w.items[t.k]; t.w.items[t.k] = item; return o
class gsl_bst_allocator(_Struct):
    __slots__ = ('bst_malloc', 'bst_free')
    def __init__(self, bst_malloc=None, bst_free=None): self.bst_malloc = bst_malloc; self.bst_free = bst_free
