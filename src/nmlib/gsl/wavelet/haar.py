"""Translated from wavelet/haar.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Ivo Alxneit
GNU General Public License, version 3 or later.
"""
from .._types import gsl_wavelet_type
ch_2 = [0.7071067811865476, 0.7071067811865476]
cg_2 = [0.7071067811865476, -0.7071067811865476]

def haar_init(h1, g1, h2, g2, nc, offset, member):
    if member != 2:
        return -1
    h1[0][h1[1]] = (ch_2, 0)
    g1[0][g1[1]] = (cg_2, 0)
    h2[0][h2[1]] = (ch_2, 0)
    g2[0][g2[1]] = (cg_2, 0)
    nc[0][nc[1]] = 2
    offset[0][offset[1]] = 0
    return 0

def haar_centered_init(h1, g1, h2, g2, nc, offset, member):
    if member != 2:
        return -1
    h1[0][h1[1]] = (ch_2, 0)
    g1[0][g1[1]] = (cg_2, 0)
    h2[0][h2[1]] = (ch_2, 0)
    g2[0][g2[1]] = (cg_2, 0)
    nc[0][nc[1]] = 2
    offset[0][offset[1]] = 1
    return 0
haar_type = gsl_wavelet_type('haar', haar_init)
haar_centered_type = gsl_wavelet_type('haar-centered', haar_centered_init)
gsl_wavelet_haar = haar_type
gsl_wavelet_haar_centered = haar_centered_type
