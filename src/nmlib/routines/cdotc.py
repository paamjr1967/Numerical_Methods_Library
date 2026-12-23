from .._rt import _drange

def cdotc(_N, _CX, _INCX, _CY, _INCY):
    """Dot product of two complex vectors using the complex conjugate of the first vector."""
    CDOTC = complex(0.0, 0.0)
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    NS = I = KX = KY = 0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    CDOTC = complex(0.0, 0.0)
    if N <= 0:
        return CDOTC
    if INCX == INCY and INCX > 0:
        NS = N*INCX
        for I in _drange(1, NS, INCX):
            CDOTC = CDOTC + CX_[oCX+I].conjugate()*CY_[oCY+I]
        return CDOTC
    KX = 1
    KY = 1
    if INCX < 0:
        KX = 1 + (1 - N)*INCX
    if INCY < 0:
        KY = 1 + (1 - N)*INCY
    for I in range(1, N + 1):
        CDOTC = CDOTC + CX_[oCX+KX].conjugate()*CY_[oCY+KY]
        KX = KX + INCX
        KY = KY + INCY
    return CDOTC
