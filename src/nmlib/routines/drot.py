from .._rt import _drange

ZERO = 0.0
ONE = 1.0

def drot(_N, _DX, _INCX, _DY, _INCY, _DC, _DS):
    """Apply a plane Givens rotation."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    DC = _DC[0][_DC[1]]
    DS = _DS[0][_DS[1]]
    W = Z = 0.0
    KX = KY = I = NSTEPS = 0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    DY_, oDY_ = _DY
    oDY = oDY_ - 1
    if N <= 0 or DS == ZERO and DC == ONE:
        return
    if not (INCX == INCY and INCX > 0):
        KX = 1
        KY = 1
        if INCX < 0:
            KX = 1 - (N - 1)*INCX
        if INCY < 0:
            KY = 1 - (N - 1)*INCY
        for I in range(1, N + 1):
            W = DX_[oDX+KX]
            Z = DY_[oDY+KY]
            DX_[oDX+KX] = DC*W + DS*Z
            DY_[oDY+KY] = -(DS*W) + DC*Z
            KX = KX + INCX
            KY = KY + INCY
        return
    NSTEPS = INCX*N
    for I in _drange(1, NSTEPS, INCX):
        W = DX_[oDX+I]
        Z = DY_[oDY+I]
        DX_[oDX+I] = DC*W + DS*Z
        DY_[oDY+I] = -(DS*W) + DC*Z
    return
