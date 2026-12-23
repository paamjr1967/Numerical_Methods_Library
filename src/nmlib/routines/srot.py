from .._rt import _drange

ZERO = 0.0
ONE = 1.0

def srot(_N, _SX, _INCX, _SY, _INCY, _SC, _SS):
    """Apply a plane Givens rotation."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    SC = _SC[0][_SC[1]]
    SS = _SS[0][_SS[1]]
    W = Z = 0.0
    KX = KY = I = NSTEPS = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    SY_, oSY_ = _SY
    oSY = oSY_ - 1
    if N <= 0 or SS == ZERO and SC == ONE:
        return
    if not (INCX == INCY and INCX > 0):
        KX = 1
        KY = 1
        if INCX < 0:
            KX = 1 - (N - 1)*INCX
        if INCY < 0:
            KY = 1 - (N - 1)*INCY
        for I in range(1, N + 1):
            W = SX_[oSX+KX]
            Z = SY_[oSY+KY]
            SX_[oSX+KX] = SC*W + SS*Z
            SY_[oSY+KY] = -(SS*W) + SC*Z
            KX = KX + INCX
            KY = KY + INCY
        return
    NSTEPS = INCX*N
    for I in _drange(1, NSTEPS, INCX):
        W = SX_[oSX+I]
        Z = SY_[oSY+I]
        SX_[oSX+I] = SC*W + SS*Z
        SY_[oSY+I] = -(SS*W) + SC*Z
    return
