"""Translated from movstat/fill.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_movstat_fill(endtype, x, idx, H, J, window):
    window_b, window_o = window or _N
    if idx >= x.size:
        gsl_error('window center index must be between 0 and n - 1', 1)
        return 0
    else:
        n = x.size
        iidx = idx
        iH = H
        iJ = J
        if endtype == 2:
            idx1 = iidx - iH if iidx - iH > 0 else 0
            idx2 = iidx + iJ if iidx + iJ < n - 1 else n - 1
        else:
            idx1 = iidx - iH
            idx2 = iidx + iJ
        window_size = idx2 - idx1 + 1 & 18446744073709551615
        for j in range(idx1, idx2 + 1):
            widx = j - idx1
            if j < 0:
                if endtype == 0:
                    window_b[window_o + widx] = 0.0
                elif endtype == 1:
                    window_b[window_o + widx] = x.data[0][x.data[1] + 0 * x.stride]
            elif j >= n:
                if endtype == 0:
                    window_b[window_o + widx] = 0.0
                elif endtype == 1:
                    window_b[window_o + widx] = x.data[0][x.data[1] + (n - 1) * x.stride]
            else:
                window_b[window_o + widx] = x.data[0][x.data[1] + j * x.stride]
        return window_size
from .._err import gsl_error
from ..vector.vector import gsl_vector_get
