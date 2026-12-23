def csrot(_N, _CX, _INCX, _CY, _INCY, _C, _S):
    """Apply a plane Givens rotation."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    C = _C[0][_C[1]]
    S = _S[0][_S[1]]
    CTEMP = complex(0.0, 0.0)
    I = IX = IY = 0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    if N <= 0:
        return
    if INCX == 1 and INCY == 1:
        for I in range(1, N + 1):
            CTEMP = C*CX_[oCX+I] + S*CY_[oCY+I]
            CY_[oCY+I] = C*CY_[oCY+I] - S*CX_[oCX+I]
            CX_[oCX+I] = CTEMP
        return
    IX = 1
    IY = 1
    if INCX < 0:
        IX = (-N + 1)*INCX + 1
    if INCY < 0:
        IY = (-N + 1)*INCY + 1
    for I in range(1, N + 1):
        CTEMP = C*CX_[oCX+IX] + S*CY_[oCY+IY]
        CY_[oCY+IY] = C*CY_[oCY+IY] - S*CX_[oCX+IX]
        CX_[oCX+IX] = CTEMP
        IX = IX + INCX
        IY = IY + INCY
    return
