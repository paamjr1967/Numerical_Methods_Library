"""Translated from interpolation/interp2d.c of the GNU Scientific Library 2.9.
Copyright 2012 David Zaslavsky
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _nan
from .._types import gsl_interp2d

def gsl_interp2d_alloc(T, xsize, ysize):
    if xsize < T.min_size or ysize < T.min_size:
        gsl_error('insufficient number of points for interpolation type', 4)
        return None
    interp = gsl_interp2d()
    if interp is None:
        gsl_error('failed to allocate space for gsl_interp2d struct', 8)
        return None
    interp.type_ = T
    interp.xsize = xsize
    interp.ysize = ysize
    if interp.type_.alloc is None:
        interp.state = None
        return interp
    interp.state = interp.type_.alloc(xsize, ysize)
    if interp.state is None:
        gsl_error('failed to allocate space for gsl_interp2d state', 8)
        return None
    return interp

def gsl_interp2d_free(interp):
    if not interp is not None:
        return
    if interp.type_.free is not None:
        interp.type_.free(interp.state)

def gsl_interp2d_init(interp, xarr, yarr, zarr, xsize, ysize):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    if xsize != interp.xsize or ysize != interp.ysize:
        gsl_error('data must match size of interpolation object', 4)
        return 4
    for i in range(1, xsize):
        if xarr_b[xarr_o + (i - 1)] >= xarr_b[xarr_o + i]:
            gsl_error('x values must be strictly increasing', 4)
            return 4
    for i in range(1, ysize):
        if yarr_b[yarr_o + (i - 1)] >= yarr_b[yarr_o + i]:
            gsl_error('y values must be strictly increasing', 4)
            return 4
    interp.xmin = xarr_b[xarr_o]
    interp.xmax = xarr_b[xarr_o + (xsize - 1)]
    interp.ymin = yarr_b[yarr_o]
    interp.ymax = yarr_b[yarr_o + (ysize - 1)]
    status = interp.type_.init(interp.state, xarr, yarr, zarr, xsize, ysize)
    return status

def interp2d_eval(evaluator, interp, xarr, yarr, zarr, x, y, xa, ya, result):
    if ((x < interp.xmin or x > interp.xmax) or y < interp.ymin) or y > interp.ymax:
        result[0][result[1]] = _nan
        return 1
    return evaluator(interp.state, xarr, yarr, zarr, interp.xsize, interp.ysize, x, y, xa, ya, result)

def interp2d_eval_extrap(evaluator, interp, xarr, yarr, zarr, x, y, xa, ya, result):
    return evaluator(interp.state, xarr, yarr, zarr, interp.xsize, interp.ysize, x, y, xa, ya, result)

def gsl_interp2d_eval(interp, xarr, yarr, zarr, x, y, xa, ya):
    z = [0.0]
    status = gsl_interp2d_eval_e(interp, xarr, yarr, zarr, x, y, xa, ya, (z, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return z[0]

def gsl_interp2d_eval_extrap(interp, xarr, yarr, zarr, x, y, xa, ya):
    z = [0.0]
    status = interp2d_eval_extrap(interp.type_.eval, interp, xarr, yarr, zarr, x, y, xa, ya, (z, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return z[0]

def gsl_interp2d_eval_e(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval(interp.type_.eval, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_eval_e_extrap(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval_extrap(interp.type_.eval, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_eval_extrap_e(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval_extrap(interp.type_.eval, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_eval_deriv_x(interp, xarr, yarr, zarr, x, y, xa, ya):
    z = [0.0]
    status = gsl_interp2d_eval_deriv_x_e(interp, xarr, yarr, zarr, x, y, xa, ya, (z, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return z[0]

def gsl_interp2d_eval_deriv_x_e(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval(interp.type_.eval_deriv_x, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_eval_deriv_y(interp, xarr, yarr, zarr, x, y, xa, ya):
    z = [0.0]
    status = gsl_interp2d_eval_deriv_y_e(interp, xarr, yarr, zarr, x, y, xa, ya, (z, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return z[0]

def gsl_interp2d_eval_deriv_y_e(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval(interp.type_.eval_deriv_y, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_eval_deriv_xx(interp, xarr, yarr, zarr, x, y, xa, ya):
    z = [0.0]
    status = gsl_interp2d_eval_deriv_xx_e(interp, xarr, yarr, zarr, x, y, xa, ya, (z, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return z[0]

def gsl_interp2d_eval_deriv_xx_e(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval(interp.type_.eval_deriv_xx, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_eval_deriv_yy(interp, xarr, yarr, zarr, x, y, xa, ya):
    z = [0.0]
    status = gsl_interp2d_eval_deriv_yy_e(interp, xarr, yarr, zarr, x, y, xa, ya, (z, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return z[0]

def gsl_interp2d_eval_deriv_yy_e(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval(interp.type_.eval_deriv_yy, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_eval_deriv_xy(interp, xarr, yarr, zarr, x, y, xa, ya):
    z = [0.0]
    status = gsl_interp2d_eval_deriv_xy_e(interp, xarr, yarr, zarr, x, y, xa, ya, (z, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return z[0]

def gsl_interp2d_eval_deriv_xy_e(interp, xarr, yarr, zarr, x, y, xa, ya, z):
    return interp2d_eval(interp.type_.eval_deriv_xy, interp, xarr, yarr, zarr, x, y, xa, ya, z)

def gsl_interp2d_type_min_size(T):
    return T.min_size

def gsl_interp2d_min_size(interp):
    return interp.type_.min_size

def gsl_interp2d_name(interp):
    return interp.type_.name

def gsl_interp2d_idx(interp, i, j):
    if i >= interp.xsize:
        gsl_error('x index out of range', 2)
        return 0
    elif j >= interp.ysize:
        gsl_error('y index out of range', 2)
        return 0
    else:
        return j * interp.xsize + i

def gsl_interp2d_set(interp, zarr, i, j, z):
    if i >= interp.xsize:
        gsl_error('x index out of range', 2)
        return 2
    elif j >= interp.ysize:
        gsl_error('y index out of range', 2)
        return 2
    else:
        zarr[0][zarr[1] + (j * interp.xsize + i)] = z
        return 0

def gsl_interp2d_get(interp, zarr, i, j):
    if i >= interp.xsize:
        gsl_error('x index out of range', 2)
        return 0.0
    elif j >= interp.ysize:
        gsl_error('y index out of range', 2)
        return 0.0
    else:
        return zarr[0][zarr[1] + (j * interp.xsize + i)]
from .._err import gsl_error
