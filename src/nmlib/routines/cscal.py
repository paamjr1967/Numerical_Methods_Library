def cscal(_N, _CA, _CX, _INCX):
    """Multiply a vector by a constant."""
    N = _N[0][_N[1]]
    CA = _CA[0][_CA[1]]
    INCX = _INCX[0][_INCX[1]]
    I = IX = 0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    if N <= 0:
        return
    if INCX == 1:
        for I in range(1, N + 1):
            CX_[oCX+I] = CA*CX_[oCX+I]
        return
    IX = 1
    if INCX < 0:
        IX = (-N + 1)*INCX + 1
    for I in range(1, N + 1):
        CX_[oCX+IX] = CA*CX_[oCX+IX]
        IX = IX + INCX
    return
