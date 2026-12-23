def cdcdot(_N, _CB, _CX, _INCX, _CY, _INCY):
    """Compute the inner product of two vectors with extended precision accumulation."""
    CDCDOT = complex(0.0, 0.0)
    N = _N[0][_N[1]]
    CB = _CB[0][_CB[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    KX = KY = 0
    DSDOTR = DSDOTI = DT1 = DT2 = DT3 = DT4 = 0.0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    DSDOTR = CB.real
    DSDOTI = CB.imag
    if N <= 0:
        CDCDOT = complex(DSDOTR, DSDOTI)
        return CDCDOT
    KX = 1
    KY = 1
    if INCX < 0:
        KX = 1 + (1 - N)*INCX
    if INCY < 0:
        KY = 1 + (1 - N)*INCY
    for I in range(1, N + 1):
        DT1 = CX_[oCX+KX].real
        DT2 = CY_[oCY+KY].real
        DT3 = CX_[oCX+KX].imag
        DT4 = CY_[oCY+KY].imag
        DSDOTR = DSDOTR + DT1*DT2 - DT3*DT4
        DSDOTI = DSDOTI + DT1*DT4 + DT3*DT2
        KX = KX + INCX
        KY = KY + INCY
    CDCDOT = complex(DSDOTR, DSDOTI)
    return CDCDOT
