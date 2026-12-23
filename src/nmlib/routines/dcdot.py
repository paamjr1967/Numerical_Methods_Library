def dcdot(_N, _FM, _CX, _INCX, _CY, _INCY, _DCR, _DCI):
    """Compute the inner product of two vectors with extended precision accumulation and result."""
    N = _N[0][_N[1]]
    FM = _FM[0][_FM[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    DCR_, oDCR = _DCR
    DCI_, oDCI = _DCI
    KX = KY = 0
    DT1 = DT2 = DT3 = DT4 = 0.0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    DCR_[oDCR] = 0.0
    DCI_[oDCI] = 0.0
    if N <= 0:
        return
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
        DCR_[oDCR] = DCR_[oDCR] + DT1*DT2 - FM*(DT3*DT4)
        DCI_[oDCI] = DCI_[oDCI] + DT1*DT4 + FM*(DT3*DT2)
        KX = KX + INCX
        KY = KY + INCY
    return
