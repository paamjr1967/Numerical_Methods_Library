from .._rt import _drange

def sdsdot(_N, _SB, _SX, _INCX, _SY, _INCY):
    """Compute the inner product of two vectors with extended precision accumulation."""
    SDSDOT = 0.0
    N = _N[0][_N[1]]
    SB = _SB[0][_SB[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    DSDOT = 0.0
    NS = I = KX = KY = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    SY_, oSY_ = _SY
    oSY = oSY_ - 1
    DSDOT = SB
    if N <= 0:
        SDSDOT = DSDOT
        return SDSDOT
    if INCX == INCY and INCX > 0:
        NS = N*INCX
        for I in _drange(1, NS, INCX):
            DSDOT = DSDOT + SX_[oSX+I]*SY_[oSY+I]
        SDSDOT = DSDOT
        return SDSDOT
    KX = 1
    KY = 1
    if INCX < 0:
        KX = 1 + (1 - N)*INCX
    if INCY < 0:
        KY = 1 + (1 - N)*INCY
    for I in range(1, N + 1):
        DSDOT = DSDOT + SX_[oSX+KX]*SY_[oSY+KY]
        KX = KX + INCX
        KY = KY + INCY
    SDSDOT = DSDOT
    return SDSDOT
