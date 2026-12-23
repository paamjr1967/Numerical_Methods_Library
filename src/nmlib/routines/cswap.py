from .._rt import _drange

def cswap(_N, _CX, _INCX, _CY, _INCY):
    """Interchange two vectors."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    CTEMP = complex(0.0, 0.0)
    NS = I = KX = KY = 0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    if N <= 0:
        return
    if INCX == INCY and INCX > 0:
        NS = N*INCX
        for I in _drange(1, NS, INCX):
            CTEMP = CX_[oCX+I]
            CX_[oCX+I] = CY_[oCY+I]
            CY_[oCY+I] = CTEMP
        return
    KX = 1
    KY = 1
    if INCX < 0:
        KX = 1 + (1 - N)*INCX
    if INCY < 0:
        KY = 1 + (1 - N)*INCY
    for I in range(1, N + 1):
        CTEMP = CX_[oCX+KX]
        CX_[oCX+KX] = CY_[oCY+KY]
        CY_[oCY+KY] = CTEMP
        KX = KX + INCX
        KY = KY + INCY
    return
