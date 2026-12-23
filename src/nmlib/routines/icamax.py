def icamax(_N, _CX, _INCX):
    """Find the smallest index of the component of a complex vector having the maximum sum of magnitudes of real and imaginary parts."""
    ICAMAX = 0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    SMAX = XMAG = 0.0
    I = IX = 0
    ZDUM = complex(0.0, 0.0)
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    ICAMAX = 0
    if N <= 0:
        return ICAMAX
    ICAMAX = 1
    if N == 1:
        return ICAMAX
    if INCX == 1:
        SMAX = CABS1(CX_[oCX+1])
        for I in range(2, N + 1):
            XMAG = CABS1(CX_[oCX+I])
            if XMAG > SMAX:
                ICAMAX = I
                SMAX = XMAG
        return ICAMAX
    IX = 1
    if INCX < 0:
        IX = (-N + 1)*INCX + 1
    SMAX = CABS1(CX_[oCX+IX])
    IX = IX + INCX
    for I in range(2, N + 1):
        XMAG = CABS1(CX_[oCX+IX])
        if XMAG > SMAX:
            ICAMAX = I
            SMAX = XMAG
        IX = IX + INCX
    return ICAMAX
