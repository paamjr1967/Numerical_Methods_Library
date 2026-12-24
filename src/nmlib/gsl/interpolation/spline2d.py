"""Translated from interpolation/spline2d.c of the GNU Scientific Library 2.9.
Copyright 2012 David Zaslavsky
GNU General Public License, version 3 or later.
"""
from .._rt import _cpy
from .._types import gsl_spline2d

def gsl_spline2d_alloc(T, xsize, ysize):
    if xsize < T.min_size or ysize < T.min_size:
        gsl_error('insufficient number of points for interpolation type', 4)
        return None
    interp = gsl_spline2d()
    if interp is None:
        gsl_error('failed to allocate space for gsl_spline2d struct', 8)
        return None
    interp.interp_object.type_ = T
    interp.interp_object.xsize = xsize
    interp.interp_object.ysize = ysize
    if interp.interp_object.type_.alloc is None:
        interp.interp_object.state = None
    else:
        interp.interp_object.state = interp.interp_object.type_.alloc(xsize, ysize)
        if interp.interp_object.state is None:
            gsl_spline2d_free(interp)
            gsl_error('failed to allocate space for gsl_spline2d state', 8)
            return None
    array_mem = ([0.0] * (xsize + ysize + xsize * ysize), 0)
    if array_mem is None:
        gsl_spline2d_free(interp)
        gsl_error('failed to allocate space for data arrays', 8)
        return None
    interp.xarr = array_mem
    interp.yarr = (array_mem[0], array_mem[1] + xsize)
    interp.zarr = (array_mem[0], array_mem[1] + xsize + ysize)
    return interp

def gsl_spline2d_init(interp, xarr, yarr, zarr, xsize, ysize):
    status = gsl_interp2d_init(interp.interp_object, xarr, yarr, zarr, xsize, ysize)
    _cpy(interp.xarr, xarr, xsize)
    _cpy(interp.yarr, yarr, ysize)
    _cpy(interp.zarr, zarr, xsize * ysize)
    return status

def gsl_spline2d_free(interp):
    if not interp is not None:
        return
    if interp.interp_object.type_.free is not None:
        interp.interp_object.type_.free(interp.interp_object.state)

def gsl_spline2d_eval(interp, x, y, xa, ya):
    return gsl_interp2d_eval(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya)

def gsl_spline2d_eval_e(interp, x, y, xa, ya, z):
    return gsl_interp2d_eval_e(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya, z)

def gsl_spline2d_eval_extrap(interp, x, y, xa, ya):
    return gsl_interp2d_eval_extrap(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya)

def gsl_spline2d_eval_extrap_e(interp, x, y, xa, ya, z):
    return gsl_interp2d_eval_extrap_e(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya, z)

def gsl_spline2d_eval_deriv_x(interp, x, y, xa, ya):
    return gsl_interp2d_eval_deriv_x(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya)

def gsl_spline2d_eval_deriv_x_e(interp, x, y, xa, ya, z):
    return gsl_interp2d_eval_deriv_x_e(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya, z)

def gsl_spline2d_eval_deriv_y(interp, x, y, xa, ya):
    return gsl_interp2d_eval_deriv_y(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya)

def gsl_spline2d_eval_deriv_y_e(interp, x, y, xa, ya, z):
    return gsl_interp2d_eval_deriv_y_e(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya, z)

def gsl_spline2d_eval_deriv_xx(interp, x, y, xa, ya):
    return gsl_interp2d_eval_deriv_xx(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya)

def gsl_spline2d_eval_deriv_xx_e(interp, x, y, xa, ya, z):
    return gsl_interp2d_eval_deriv_xx_e(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya, z)

def gsl_spline2d_eval_deriv_yy(interp, x, y, xa, ya):
    return gsl_interp2d_eval_deriv_yy(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya)

def gsl_spline2d_eval_deriv_yy_e(interp, x, y, xa, ya, z):
    return gsl_interp2d_eval_deriv_yy_e(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya, z)

def gsl_spline2d_eval_deriv_xy(interp, x, y, xa, ya):
    return gsl_interp2d_eval_deriv_xy(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya)

def gsl_spline2d_eval_deriv_xy_e(interp, x, y, xa, ya, z):
    return gsl_interp2d_eval_deriv_xy_e(interp.interp_object, interp.xarr, interp.yarr, interp.zarr, x, y, xa, ya, z)

def gsl_spline2d_min_size(interp):
    return gsl_interp2d_min_size(interp.interp_object)

def gsl_spline2d_name(interp):
    return gsl_interp2d_name(interp.interp_object)

def gsl_spline2d_set(interp, zarr, i, j, z):
    return gsl_interp2d_set(interp.interp_object, zarr, i, j, z)

def gsl_spline2d_get(interp, zarr, i, j):
    return gsl_interp2d_get(interp.interp_object, zarr, i, j)
from .._err import gsl_error
from ..interpolation.interp2d import gsl_interp2d_eval, gsl_interp2d_eval_deriv_x, gsl_interp2d_eval_deriv_x_e, gsl_interp2d_eval_deriv_xx, gsl_interp2d_eval_deriv_xx_e, gsl_interp2d_eval_deriv_xy, gsl_interp2d_eval_deriv_xy_e, gsl_interp2d_eval_deriv_y, gsl_interp2d_eval_deriv_y_e, gsl_interp2d_eval_deriv_yy, gsl_interp2d_eval_deriv_yy_e, gsl_interp2d_eval_e, gsl_interp2d_eval_extrap, gsl_interp2d_eval_extrap_e, gsl_interp2d_get, gsl_interp2d_init, gsl_interp2d_min_size, gsl_interp2d_name, gsl_interp2d_set
