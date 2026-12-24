"""Translated from interpolation/bilinear.c of the GNU Scientific Library 2.9.
Copyright 2012 David Zaslavsky
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv
from .._types import gsl_interp2d_type

def bilinear_init(state, xa, ya, za, xsize, ysize):
    return 0

def bilinear_eval(state, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    if xa is not None:
        xi = gsl_interp_accel_find(xa, xarr, xsize, x)
    else:
        xi = gsl_interp_bsearch(xarr, x, 0, xsize - 1 & 18446744073709551615)
    if ya is not None:
        yi = gsl_interp_accel_find(ya, yarr, ysize, y)
    else:
        yi = gsl_interp_bsearch(yarr, y, 0, ysize - 1 & 18446744073709551615)
    xmin = xarr_b[xarr_o + xi]
    xmax = xarr_b[xarr_o + (xi + 1)]
    ymin = yarr_b[yarr_o + yi]
    ymax = yarr_b[yarr_o + (yi + 1)]
    zminmin = zarr_b[zarr_o + (yi * xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    z[0][z[1]] = (1.0 - t) * (1.0 - u) * zminmin + t * (1.0 - u) * zmaxmin + (1.0 - t) * u * zminmax + t * u * zmaxmax
    return 0

def bilinear_deriv_x(state, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_p):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    if xa is not None:
        xi = gsl_interp_accel_find(xa, xarr, xsize, x)
    else:
        xi = gsl_interp_bsearch(xarr, x, 0, xsize - 1 & 18446744073709551615)
    if ya is not None:
        yi = gsl_interp_accel_find(ya, yarr, ysize, y)
    else:
        yi = gsl_interp_bsearch(yarr, y, 0, ysize - 1 & 18446744073709551615)
    xmin = xarr_b[xarr_o + xi]
    xmax = xarr_b[xarr_o + (xi + 1)]
    ymin = yarr_b[yarr_o + yi]
    ymax = yarr_b[yarr_o + (yi + 1)]
    zminmin = zarr_b[zarr_o + (yi * xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    z_p[0][z_p[1]] = dt * (-(1.0 - u) * zminmin + (1.0 - u) * zmaxmin - u * zminmax + u * zmaxmax)
    return 0

def bilinear_deriv_y(state, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_p):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    if xa is not None:
        xi = gsl_interp_accel_find(xa, xarr, xsize, x)
    else:
        xi = gsl_interp_bsearch(xarr, x, 0, xsize - 1 & 18446744073709551615)
    if ya is not None:
        yi = gsl_interp_accel_find(ya, yarr, ysize, y)
    else:
        yi = gsl_interp_bsearch(yarr, y, 0, ysize - 1 & 18446744073709551615)
    xmin = xarr_b[xarr_o + xi]
    xmax = xarr_b[xarr_o + (xi + 1)]
    ymin = yarr_b[yarr_o + yi]
    ymax = yarr_b[yarr_o + (yi + 1)]
    zminmin = zarr_b[zarr_o + (yi * xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    z_p[0][z_p[1]] = du * (-(1.0 - t) * zminmin - t * zmaxmin + (1.0 - t) * zminmax + t * zmaxmax)
    return 0

def bilinear_deriv2(state, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_pp):
    z_pp[0][z_pp[1]] = 0.0
    return 0

def bilinear_derivxy(state, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_pp):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    if xa is not None:
        xi = gsl_interp_accel_find(xa, xarr, xsize, x)
    else:
        xi = gsl_interp_bsearch(xarr, x, 0, xsize - 1 & 18446744073709551615)
    if ya is not None:
        yi = gsl_interp_accel_find(ya, yarr, ysize, y)
    else:
        yi = gsl_interp_bsearch(yarr, y, 0, ysize - 1 & 18446744073709551615)
    xmin = xarr_b[xarr_o + xi]
    xmax = xarr_b[xarr_o + (xi + 1)]
    ymin = yarr_b[yarr_o + yi]
    ymax = yarr_b[yarr_o + (yi + 1)]
    zminmin = zarr_b[zarr_o + (yi * xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    z_pp[0][z_pp[1]] = dt * du * (zminmin - zmaxmin - zminmax + zmaxmax)
    return 0
bilinear_type = gsl_interp2d_type('bilinear', 2, None, bilinear_init, bilinear_eval, bilinear_deriv_x, bilinear_deriv_y, bilinear_deriv2, bilinear_derivxy, bilinear_deriv2, None)
gsl_interp2d_bilinear = bilinear_type
from ..interpolation.inline import gsl_interp_accel_find, gsl_interp_bsearch
