"""Translated from interpolation/bicubic.c of the GNU Scientific Library 2.9.
Copyright 2012 David Zaslavsky
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _ps
from .._types import gsl_interp2d_type

class bicubic_state_t(_Struct):
    __slots__ = ('zx', 'zy', 'zxy', 'xsize', 'ysize')

    def __init__(self, zx=None, zy=None, zxy=None, xsize=0, ysize=0):
        self.zx = zx
        self.zy = zy
        self.zxy = zxy
        self.xsize = xsize
        self.ysize = ysize

    def copy(self):
        return bicubic_state_t(self.zx, self.zy, self.zxy, self.xsize, self.ysize)

def bicubic_alloc(xsize, ysize):
    state = bicubic_state_t()
    if state is None:
        gsl_error('failed to allocate space for state', 8)
        return None
    state.zx = ([0.0] * (xsize * ysize), 0)
    if state.zx is None:
        bicubic_free(state)
        gsl_error('failed to allocate space for zx', 8)
        return None
    state.zy = ([0.0] * (xsize * ysize), 0)
    if state.zy is None:
        bicubic_free(state)
        gsl_error('failed to allocate space for zy', 8)
        return None
    state.zxy = ([0.0] * (xsize * ysize), 0)
    if state.zxy is None:
        bicubic_free(state)
        gsl_error('failed to allocate space for zxy', 8)
        return None
    state.xsize = xsize
    state.ysize = ysize
    return state

def bicubic_free(vstate):
    state = _ps(vstate, bicubic_state_t)
    if not state is not None:
        return

def bicubic_init(vstate, xa, ya, za, xsize, ysize):
    xa_b, xa_o = xa or _N
    ya_b, ya_o = ya or _N
    za_b, za_o = za or _N
    state = _ps(vstate, bicubic_state_t)
    acc = gsl_interp_accel_alloc()
    x = gsl_vector_alloc(xsize)
    y = gsl_vector_alloc(xsize)
    spline = gsl_spline_alloc(gsl_interp_cspline, xsize)
    for j in range((ysize - 1 & 18446744073709551615) + 1):
        for i in range((xsize - 1 & 18446744073709551615) + 1):
            gsl_vector_set(x, i, xa_b[xa_o + i])
            gsl_vector_set(y, i, za_b[za_o + (j * state.xsize + i)])
        gsl_spline_init(spline, x.data, y.data, xsize)
        for i in range((xsize - 1 & 18446744073709551615) + 1):
            state.zx[0][state.zx[1] + (j * state.xsize + i)] = gsl_spline_eval_deriv(spline, xa_b[xa_o + i], acc)
    gsl_vector_free(x)
    gsl_vector_free(y)
    gsl_spline_free(spline)
    gsl_interp_accel_reset(acc)
    x = gsl_vector_alloc(ysize)
    y = gsl_vector_alloc(ysize)
    spline = gsl_spline_alloc(gsl_interp_cspline, ysize)
    for i in range((xsize - 1 & 18446744073709551615) + 1):
        for j in range((ysize - 1 & 18446744073709551615) + 1):
            gsl_vector_set(x, j, ya_b[ya_o + j])
            gsl_vector_set(y, j, za_b[za_o + (j * state.xsize + i)])
        gsl_spline_init(spline, x.data, y.data, ysize)
        for j in range((ysize - 1 & 18446744073709551615) + 1):
            state.zy[0][state.zy[1] + (j * state.xsize + i)] = gsl_spline_eval_deriv(spline, ya_b[ya_o + j], acc)
    gsl_vector_free(x)
    gsl_vector_free(y)
    gsl_spline_free(spline)
    gsl_interp_accel_reset(acc)
    x = gsl_vector_alloc(xsize)
    y = gsl_vector_alloc(xsize)
    spline = gsl_spline_alloc(gsl_interp_cspline, xsize)
    for j in range((ysize - 1 & 18446744073709551615) + 1):
        for i in range((xsize - 1 & 18446744073709551615) + 1):
            gsl_vector_set(x, i, xa_b[xa_o + i])
            gsl_vector_set(y, i, state.zy[0][state.zy[1] + (j * state.xsize + i)])
        gsl_spline_init(spline, x.data, y.data, xsize)
        for i in range((xsize - 1 & 18446744073709551615) + 1):
            state.zxy[0][state.zxy[1] + (j * state.xsize + i)] = gsl_spline_eval_deriv(spline, xa_b[xa_o + i], acc)
    gsl_vector_free(x)
    gsl_vector_free(y)
    gsl_spline_free(spline)
    gsl_interp_accel_free(acc)
    return 0

def bicubic_eval(vstate, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    state = _ps(vstate, bicubic_state_t)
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
    zminmin = zarr_b[zarr_o + (yi * state.xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * state.xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    zxminmin = state.zx[0][state.zx[1] + (yi * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + xi)], dt)
    zxminmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)], dt)
    zxmaxmin = state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))], dt)
    zxmaxmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))], dt)
    zyminmin = state.zy[0][state.zy[1] + (yi * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + xi)], du)
    zyminmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)], du)
    zymaxmin = state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))], du)
    zymaxmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))], du)
    zxyminmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + xi)], dt * du)
    zxyminmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + xi)], dt * du)
    zxymaxmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + (xi + 1))], dt * du)
    zxymaxmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + (xi + 1))], dt * du)
    t0 = 1.0
    t1 = t
    t2 = t * t
    t3 = t * t2
    u0 = 1.0
    u1 = u
    u2 = u * u
    u3 = u * u2
    z[0][z[1]] = 0.0
    v = zminmin
    z[0][z[1]] += v * t0 * u0
    v = zyminmin
    z[0][z[1]] += v * t0 * u1
    v = -3.0 * zminmin + 3.0 * zminmax - 2.0 * zyminmin - zyminmax
    z[0][z[1]] += v * t0 * u2
    v = 2.0 * zminmin - 2.0 * zminmax + zyminmin + zyminmax
    z[0][z[1]] += v * t0 * u3
    v = zxminmin
    z[0][z[1]] += v * t1 * u0
    v = zxyminmin
    z[0][z[1]] += v * t1 * u1
    v = -3.0 * zxminmin + 3.0 * zxminmax - 2.0 * zxyminmin - zxyminmax
    z[0][z[1]] += v * t1 * u2
    v = 2.0 * zxminmin - 2.0 * zxminmax + zxyminmin + zxyminmax
    z[0][z[1]] += v * t1 * u3
    v = -3.0 * zminmin + 3.0 * zmaxmin - 2.0 * zxminmin - zxmaxmin
    z[0][z[1]] += v * t2 * u0
    v = -3.0 * zyminmin + 3.0 * zymaxmin - 2.0 * zxyminmin - zxymaxmin
    z[0][z[1]] += v * t2 * u1
    v = 9.0 * zminmin - 9.0 * zmaxmin + 9.0 * zmaxmax - 9.0 * zminmax + 6.0 * zxminmin + 3.0 * zxmaxmin - 3.0 * zxmaxmax - 6.0 * zxminmax + 6.0 * zyminmin - 6.0 * zymaxmin - 3.0 * zymaxmax + 3.0 * zyminmax + 4.0 * zxyminmin + 2.0 * zxymaxmin + zxymaxmax + 2.0 * zxyminmax
    z[0][z[1]] += v * t2 * u2
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 4.0 * zxminmin - 2.0 * zxmaxmin + 2.0 * zxmaxmax + 4.0 * zxminmax - 3.0 * zyminmin + 3.0 * zymaxmin + 3.0 * zymaxmax - 3.0 * zyminmax - 2.0 * zxyminmin - zxymaxmin - zxymaxmax - 2.0 * zxyminmax
    z[0][z[1]] += v * t2 * u3
    v = 2.0 * zminmin - 2.0 * zmaxmin + zxminmin + zxmaxmin
    z[0][z[1]] += v * t3 * u0
    v = 2.0 * zyminmin - 2.0 * zymaxmin + zxyminmin + zxymaxmin
    z[0][z[1]] += v * t3 * u1
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 3.0 * zxminmin - 3.0 * zxmaxmin + 3.0 * zxmaxmax + 3.0 * zxminmax - 4.0 * zyminmin + 4.0 * zymaxmin + 2.0 * zymaxmax - 2.0 * zyminmax - 2.0 * zxyminmin - 2.0 * zxymaxmin - zxymaxmax - zxyminmax
    z[0][z[1]] += v * t3 * u2
    v = 4.0 * zminmin - 4.0 * zmaxmin + 4.0 * zmaxmax - 4.0 * zminmax + 2.0 * zxminmin + 2.0 * zxmaxmin - 2.0 * zxmaxmax - 2.0 * zxminmax + 2.0 * zyminmin - 2.0 * zymaxmin - 2.0 * zymaxmax + 2.0 * zyminmax + zxyminmin + zxymaxmin + zxymaxmax + zxyminmax
    z[0][z[1]] += v * t3 * u3
    return 0

def bicubic_deriv_x(vstate, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_p):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    state = _ps(vstate, bicubic_state_t)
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
    zminmin = zarr_b[zarr_o + (yi * state.xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * state.xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    zxminmin = state.zx[0][state.zx[1] + (yi * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + xi)], dt)
    zxminmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)], dt)
    zxmaxmin = state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))], dt)
    zxmaxmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))], dt)
    zyminmin = state.zy[0][state.zy[1] + (yi * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + xi)], du)
    zyminmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)], du)
    zymaxmin = state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))], du)
    zymaxmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))], du)
    zxyminmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + xi)], dt * du)
    zxyminmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + xi)], dt * du)
    zxymaxmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + (xi + 1))], dt * du)
    zxymaxmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + (xi + 1))], dt * du)
    t0 = 1.0
    t1 = t
    t2 = t * t
    u0 = 1.0
    u1 = u
    u2 = u * u
    u3 = u * u2
    z_p[0][z_p[1]] = 0.0
    v = zxminmin
    z_p[0][z_p[1]] += v * t0 * u0
    v = zxyminmin
    z_p[0][z_p[1]] += v * t0 * u1
    v = -3.0 * zxminmin + 3.0 * zxminmax - 2.0 * zxyminmin - zxyminmax
    z_p[0][z_p[1]] += v * t0 * u2
    v = 2.0 * zxminmin - 2.0 * zxminmax + zxyminmin + zxyminmax
    z_p[0][z_p[1]] += v * t0 * u3
    v = -3.0 * zminmin + 3.0 * zmaxmin - 2.0 * zxminmin - zxmaxmin
    z_p[0][z_p[1]] += 2.0 * v * t1 * u0
    v = -3.0 * zyminmin + 3.0 * zymaxmin - 2.0 * zxyminmin - zxymaxmin
    z_p[0][z_p[1]] += 2.0 * v * t1 * u1
    v = 9.0 * zminmin - 9.0 * zmaxmin + 9.0 * zmaxmax - 9.0 * zminmax + 6.0 * zxminmin + 3.0 * zxmaxmin - 3.0 * zxmaxmax - 6.0 * zxminmax + 6.0 * zyminmin - 6.0 * zymaxmin - 3.0 * zymaxmax + 3.0 * zyminmax + 4.0 * zxyminmin + 2.0 * zxymaxmin + zxymaxmax + 2.0 * zxyminmax
    z_p[0][z_p[1]] += 2.0 * v * t1 * u2
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 4.0 * zxminmin - 2.0 * zxmaxmin + 2.0 * zxmaxmax + 4.0 * zxminmax - 3.0 * zyminmin + 3.0 * zymaxmin + 3.0 * zymaxmax - 3.0 * zyminmax - 2.0 * zxyminmin - zxymaxmin - zxymaxmax - 2.0 * zxyminmax
    z_p[0][z_p[1]] += 2.0 * v * t1 * u3
    v = 2.0 * zminmin - 2.0 * zmaxmin + zxminmin + zxmaxmin
    z_p[0][z_p[1]] += 3.0 * v * t2 * u0
    v = 2.0 * zyminmin - 2.0 * zymaxmin + zxyminmin + zxymaxmin
    z_p[0][z_p[1]] += 3.0 * v * t2 * u1
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 3.0 * zxminmin - 3.0 * zxmaxmin + 3.0 * zxmaxmax + 3.0 * zxminmax - 4.0 * zyminmin + 4.0 * zymaxmin + 2.0 * zymaxmax - 2.0 * zyminmax - 2.0 * zxyminmin - 2.0 * zxymaxmin - zxymaxmax - zxyminmax
    z_p[0][z_p[1]] += 3.0 * v * t2 * u2
    v = 4.0 * zminmin - 4.0 * zmaxmin + 4.0 * zmaxmax - 4.0 * zminmax + 2.0 * zxminmin + 2.0 * zxmaxmin - 2.0 * zxmaxmax - 2.0 * zxminmax + 2.0 * zyminmin - 2.0 * zymaxmin - 2.0 * zymaxmax + 2.0 * zyminmax + zxyminmin + zxymaxmin + zxymaxmax + zxyminmax
    z_p[0][z_p[1]] += 3.0 * v * t2 * u3
    z_p[0][z_p[1]] *= dt
    return 0

def bicubic_deriv_y(vstate, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_p):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    state = _ps(vstate, bicubic_state_t)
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
    zminmin = zarr_b[zarr_o + (yi * state.xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * state.xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    zxminmin = state.zx[0][state.zx[1] + (yi * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + xi)], dt)
    zxminmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)], dt)
    zxmaxmin = state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))], dt)
    zxmaxmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))], dt)
    zyminmin = state.zy[0][state.zy[1] + (yi * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + xi)], du)
    zyminmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)], du)
    zymaxmin = state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))], du)
    zymaxmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))], du)
    zxyminmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + xi)], dt * du)
    zxyminmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + xi)], dt * du)
    zxymaxmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + (xi + 1))], dt * du)
    zxymaxmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + (xi + 1))], dt * du)
    t0 = 1.0
    t1 = t
    t2 = t * t
    t3 = t * t2
    u0 = 1.0
    u1 = u
    u2 = u * u
    z_p[0][z_p[1]] = 0.0
    v = zyminmin
    z_p[0][z_p[1]] += v * t0 * u0
    v = -3.0 * zminmin + 3.0 * zminmax - 2.0 * zyminmin - zyminmax
    z_p[0][z_p[1]] += 2.0 * v * t0 * u1
    v = 2.0 * zminmin - 2.0 * zminmax + zyminmin + zyminmax
    z_p[0][z_p[1]] += 3.0 * v * t0 * u2
    v = zxyminmin
    z_p[0][z_p[1]] += v * t1 * u0
    v = -3.0 * zxminmin + 3.0 * zxminmax - 2.0 * zxyminmin - zxyminmax
    z_p[0][z_p[1]] += 2.0 * v * t1 * u1
    v = 2.0 * zxminmin - 2.0 * zxminmax + zxyminmin + zxyminmax
    z_p[0][z_p[1]] += 3.0 * v * t1 * u2
    v = -3.0 * zyminmin + 3.0 * zymaxmin - 2.0 * zxyminmin - zxymaxmin
    z_p[0][z_p[1]] += v * t2 * u0
    v = 9.0 * zminmin - 9.0 * zmaxmin + 9.0 * zmaxmax - 9.0 * zminmax + 6.0 * zxminmin + 3.0 * zxmaxmin - 3.0 * zxmaxmax - 6.0 * zxminmax + 6.0 * zyminmin - 6.0 * zymaxmin - 3.0 * zymaxmax + 3.0 * zyminmax + 4.0 * zxyminmin + 2.0 * zxymaxmin + zxymaxmax + 2.0 * zxyminmax
    z_p[0][z_p[1]] += 2.0 * v * t2 * u1
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 4.0 * zxminmin - 2.0 * zxmaxmin + 2.0 * zxmaxmax + 4.0 * zxminmax - 3.0 * zyminmin + 3.0 * zymaxmin + 3.0 * zymaxmax - 3.0 * zyminmax - 2.0 * zxyminmin - zxymaxmin - zxymaxmax - 2.0 * zxyminmax
    z_p[0][z_p[1]] += 3.0 * v * t2 * u2
    v = 2.0 * zyminmin - 2.0 * zymaxmin + zxyminmin + zxymaxmin
    z_p[0][z_p[1]] += v * t3 * u0
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 3.0 * zxminmin - 3.0 * zxmaxmin + 3.0 * zxmaxmax + 3.0 * zxminmax - 4.0 * zyminmin + 4.0 * zymaxmin + 2.0 * zymaxmax - 2.0 * zyminmax - 2.0 * zxyminmin - 2.0 * zxymaxmin - zxymaxmax - zxyminmax
    z_p[0][z_p[1]] += 2.0 * v * t3 * u1
    v = 4.0 * zminmin - 4.0 * zmaxmin + 4.0 * zmaxmax - 4.0 * zminmax + 2.0 * zxminmin + 2.0 * zxmaxmin - 2.0 * zxmaxmax - 2.0 * zxminmax + 2.0 * zyminmin - 2.0 * zymaxmin - 2.0 * zymaxmax + 2.0 * zyminmax + zxyminmin + zxymaxmin + zxymaxmax + zxyminmax
    z_p[0][z_p[1]] += 3.0 * v * t3 * u2
    z_p[0][z_p[1]] *= du
    return 0

def bicubic_deriv_xx(vstate, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_pp):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    state = _ps(vstate, bicubic_state_t)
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
    zminmin = zarr_b[zarr_o + (yi * state.xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * state.xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    zxminmin = state.zx[0][state.zx[1] + (yi * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + xi)], dt)
    zxminmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)], dt)
    zxmaxmin = state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))], dt)
    zxmaxmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))], dt)
    zyminmin = state.zy[0][state.zy[1] + (yi * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + xi)], du)
    zyminmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)], du)
    zymaxmin = state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))], du)
    zymaxmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))], du)
    zxyminmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + xi)], dt * du)
    zxyminmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + xi)], dt * du)
    zxymaxmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + (xi + 1))], dt * du)
    zxymaxmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + (xi + 1))], dt * du)
    t0 = 1.0
    t1 = t
    u0 = 1.0
    u1 = u
    u2 = u * u
    u3 = u * u2
    z_pp[0][z_pp[1]] = 0.0
    v = -3.0 * zminmin + 3.0 * zmaxmin - 2.0 * zxminmin - zxmaxmin
    z_pp[0][z_pp[1]] += 2.0 * v * t0 * u0
    v = -3.0 * zyminmin + 3.0 * zymaxmin - 2.0 * zxyminmin - zxymaxmin
    z_pp[0][z_pp[1]] += 2.0 * v * t0 * u1
    v = 9.0 * zminmin - 9.0 * zmaxmin + 9.0 * zmaxmax - 9.0 * zminmax + 6.0 * zxminmin + 3.0 * zxmaxmin - 3.0 * zxmaxmax - 6.0 * zxminmax + 6.0 * zyminmin - 6.0 * zymaxmin - 3.0 * zymaxmax + 3.0 * zyminmax + 4.0 * zxyminmin + 2.0 * zxymaxmin + zxymaxmax + 2.0 * zxyminmax
    z_pp[0][z_pp[1]] += 2.0 * v * t0 * u2
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 4.0 * zxminmin - 2.0 * zxmaxmin + 2.0 * zxmaxmax + 4.0 * zxminmax - 3.0 * zyminmin + 3.0 * zymaxmin + 3.0 * zymaxmax - 3.0 * zyminmax - 2.0 * zxyminmin - zxymaxmin - zxymaxmax - 2.0 * zxyminmax
    z_pp[0][z_pp[1]] += 2.0 * v * t0 * u3
    v = 2.0 * zminmin - 2.0 * zmaxmin + zxminmin + zxmaxmin
    z_pp[0][z_pp[1]] += 6.0 * v * t1 * u0
    v = 2.0 * zyminmin - 2.0 * zymaxmin + zxyminmin + zxymaxmin
    z_pp[0][z_pp[1]] += 6.0 * v * t1 * u1
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 3.0 * zxminmin - 3.0 * zxmaxmin + 3.0 * zxmaxmax + 3.0 * zxminmax - 4.0 * zyminmin + 4.0 * zymaxmin + 2.0 * zymaxmax - 2.0 * zyminmax - 2.0 * zxyminmin - 2.0 * zxymaxmin - zxymaxmax - zxyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t1 * u2
    v = 4.0 * zminmin - 4.0 * zmaxmin + 4.0 * zmaxmax - 4.0 * zminmax + 2.0 * zxminmin + 2.0 * zxmaxmin - 2.0 * zxmaxmax - 2.0 * zxminmax + 2.0 * zyminmin - 2.0 * zymaxmin - 2.0 * zymaxmax + 2.0 * zyminmax + zxyminmin + zxymaxmin + zxymaxmax + zxyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t1 * u3
    z_pp[0][z_pp[1]] *= dt * dt
    return 0

def bicubic_deriv_xy(vstate, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_pp):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    state = _ps(vstate, bicubic_state_t)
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
    zminmin = zarr_b[zarr_o + (yi * state.xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * state.xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    zxminmin = state.zx[0][state.zx[1] + (yi * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + xi)], dt)
    zxminmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)], dt)
    zxmaxmin = state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))], dt)
    zxmaxmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))], dt)
    zyminmin = state.zy[0][state.zy[1] + (yi * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + xi)], du)
    zyminmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)], du)
    zymaxmin = state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))], du)
    zymaxmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))], du)
    zxyminmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + xi)], dt * du)
    zxyminmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + xi)], dt * du)
    zxymaxmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + (xi + 1))], dt * du)
    zxymaxmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + (xi + 1))], dt * du)
    t0 = 1.0
    t1 = t
    t2 = t * t
    u0 = 1.0
    u1 = u
    u2 = u * u
    z_pp[0][z_pp[1]] = 0.0
    v = zxyminmin
    z_pp[0][z_pp[1]] += v * t0 * u0
    v = -3.0 * zxminmin + 3.0 * zxminmax - 2.0 * zxyminmin - zxyminmax
    z_pp[0][z_pp[1]] += 2.0 * v * t0 * u1
    v = 2.0 * zxminmin - 2.0 * zxminmax + zxyminmin + zxyminmax
    z_pp[0][z_pp[1]] += 3.0 * v * t0 * u2
    v = -3.0 * zyminmin + 3.0 * zymaxmin - 2.0 * zxyminmin - zxymaxmin
    z_pp[0][z_pp[1]] += 2.0 * v * t1 * u0
    v = 9.0 * zminmin - 9.0 * zmaxmin + 9.0 * zmaxmax - 9.0 * zminmax + 6.0 * zxminmin + 3.0 * zxmaxmin - 3.0 * zxmaxmax - 6.0 * zxminmax + 6.0 * zyminmin - 6.0 * zymaxmin - 3.0 * zymaxmax + 3.0 * zyminmax + 4.0 * zxyminmin + 2.0 * zxymaxmin + zxymaxmax + 2.0 * zxyminmax
    z_pp[0][z_pp[1]] += 4.0 * v * t1 * u1
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 4.0 * zxminmin - 2.0 * zxmaxmin + 2.0 * zxmaxmax + 4.0 * zxminmax - 3.0 * zyminmin + 3.0 * zymaxmin + 3.0 * zymaxmax - 3.0 * zyminmax - 2.0 * zxyminmin - zxymaxmin - zxymaxmax - 2.0 * zxyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t1 * u2
    v = 2.0 * zyminmin - 2.0 * zymaxmin + zxyminmin + zxymaxmin
    z_pp[0][z_pp[1]] += 3.0 * v * t2 * u0
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 3.0 * zxminmin - 3.0 * zxmaxmin + 3.0 * zxmaxmax + 3.0 * zxminmax - 4.0 * zyminmin + 4.0 * zymaxmin + 2.0 * zymaxmax - 2.0 * zyminmax - 2.0 * zxyminmin - 2.0 * zxymaxmin - zxymaxmax - zxyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t2 * u1
    v = 4.0 * zminmin - 4.0 * zmaxmin + 4.0 * zmaxmax - 4.0 * zminmax + 2.0 * zxminmin + 2.0 * zxmaxmin - 2.0 * zxmaxmax - 2.0 * zxminmax + 2.0 * zyminmin - 2.0 * zymaxmin - 2.0 * zymaxmax + 2.0 * zyminmax + zxyminmin + zxymaxmin + zxymaxmax + zxyminmax
    z_pp[0][z_pp[1]] += 9.0 * v * t2 * u2
    z_pp[0][z_pp[1]] *= dt * du
    return 0

def bicubic_deriv_yy(vstate, xarr, yarr, zarr, xsize, ysize, x, y, xa, ya, z_pp):
    xarr_b, xarr_o = xarr or _N
    yarr_b, yarr_o = yarr or _N
    zarr_b, zarr_o = zarr or _N
    state = _ps(vstate, bicubic_state_t)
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
    zminmin = zarr_b[zarr_o + (yi * state.xsize + xi)]
    zminmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + xi)]
    zmaxmin = zarr_b[zarr_o + (yi * state.xsize + (xi + 1))]
    zmaxmax = zarr_b[zarr_o + ((yi + 1) * state.xsize + (xi + 1))]
    dx = xmax - xmin
    dy = ymax - ymin
    t = (x - xmin) / dx if dx else _fdiv(x - xmin, dx)
    u = (y - ymin) / dy if dy else _fdiv(y - ymin, dy)
    dt = 1.0 / dx if dx else _fdiv(1.0, dx)
    du = 1.0 / dy if dy else _fdiv(1.0, dy)
    zxminmin = state.zx[0][state.zx[1] + (yi * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + xi)], dt)
    zxminmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + xi)], dt)
    zxmaxmin = state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + (yi * state.xsize + (xi + 1))], dt)
    zxmaxmax = state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))] / dt if dt else _fdiv(state.zx[0][state.zx[1] + ((yi + 1) * state.xsize + (xi + 1))], dt)
    zyminmin = state.zy[0][state.zy[1] + (yi * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + xi)], du)
    zyminmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + xi)], du)
    zymaxmin = state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + (yi * state.xsize + (xi + 1))], du)
    zymaxmax = state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))] / du if du else _fdiv(state.zy[0][state.zy[1] + ((yi + 1) * state.xsize + (xi + 1))], du)
    zxyminmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + xi)], dt * du)
    zxyminmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + xi)], dt * du)
    zxymaxmin = _fdiv(state.zxy[0][state.zxy[1] + (yi * state.xsize + (xi + 1))], dt * du)
    zxymaxmax = _fdiv(state.zxy[0][state.zxy[1] + ((yi + 1) * state.xsize + (xi + 1))], dt * du)
    t0 = 1.0
    t1 = t
    t2 = t * t
    t3 = t * t2
    u0 = 1.0
    u1 = u
    z_pp[0][z_pp[1]] = 0.0
    v = -3.0 * zminmin + 3.0 * zminmax - 2.0 * zyminmin - zyminmax
    z_pp[0][z_pp[1]] += 2.0 * v * t0 * u0
    v = 2.0 * zminmin - 2.0 * zminmax + zyminmin + zyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t0 * u1
    v = -3.0 * zxminmin + 3.0 * zxminmax - 2.0 * zxyminmin - zxyminmax
    z_pp[0][z_pp[1]] += 2.0 * v * t1 * u0
    v = 2.0 * zxminmin - 2.0 * zxminmax + zxyminmin + zxyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t1 * u1
    v = 9.0 * zminmin - 9.0 * zmaxmin + 9.0 * zmaxmax - 9.0 * zminmax + 6.0 * zxminmin + 3.0 * zxmaxmin - 3.0 * zxmaxmax - 6.0 * zxminmax + 6.0 * zyminmin - 6.0 * zymaxmin - 3.0 * zymaxmax + 3.0 * zyminmax + 4.0 * zxyminmin + 2.0 * zxymaxmin + zxymaxmax + 2.0 * zxyminmax
    z_pp[0][z_pp[1]] += 2.0 * v * t2 * u0
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 4.0 * zxminmin - 2.0 * zxmaxmin + 2.0 * zxmaxmax + 4.0 * zxminmax - 3.0 * zyminmin + 3.0 * zymaxmin + 3.0 * zymaxmax - 3.0 * zyminmax - 2.0 * zxyminmin - zxymaxmin - zxymaxmax - 2.0 * zxyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t2 * u1
    v = -6.0 * zminmin + 6.0 * zmaxmin - 6.0 * zmaxmax + 6.0 * zminmax - 3.0 * zxminmin - 3.0 * zxmaxmin + 3.0 * zxmaxmax + 3.0 * zxminmax - 4.0 * zyminmin + 4.0 * zymaxmin + 2.0 * zymaxmax - 2.0 * zyminmax - 2.0 * zxyminmin - 2.0 * zxymaxmin - zxymaxmax - zxyminmax
    z_pp[0][z_pp[1]] += 2.0 * v * t3 * u0
    v = 4.0 * zminmin - 4.0 * zmaxmin + 4.0 * zmaxmax - 4.0 * zminmax + 2.0 * zxminmin + 2.0 * zxmaxmin - 2.0 * zxmaxmax - 2.0 * zxminmax + 2.0 * zyminmin - 2.0 * zymaxmin - 2.0 * zymaxmax + 2.0 * zyminmax + zxyminmin + zxymaxmin + zxymaxmax + zxyminmax
    z_pp[0][z_pp[1]] += 6.0 * v * t3 * u1
    z_pp[0][z_pp[1]] *= du * du
    return 0
bicubic_type = gsl_interp2d_type('bicubic', 4, bicubic_alloc, bicubic_init, bicubic_eval, bicubic_deriv_x, bicubic_deriv_y, bicubic_deriv_xx, bicubic_deriv_xy, bicubic_deriv_yy, bicubic_free)
gsl_interp2d_bicubic = bicubic_type
from .._err import gsl_error
from ..interpolation.accel import gsl_interp_accel_alloc, gsl_interp_accel_free, gsl_interp_accel_reset
from ..interpolation.inline import gsl_interp_accel_find, gsl_interp_bsearch
from ..interpolation.cspline import gsl_interp_cspline
from ..interpolation.spline import gsl_spline_alloc, gsl_spline_eval_deriv, gsl_spline_free, gsl_spline_init
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_set
