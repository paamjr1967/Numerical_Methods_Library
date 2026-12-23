def idamax(_N, _DX, _INCX):
    """Find the smallest index of that component of a vector having the maximum magnitude."""
    IDAMAX = 0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    DMAX = XMAG = 0.0
    I = IX = 0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    IDAMAX = 0
    if N <= 0:
        return IDAMAX
    IDAMAX = 1
    if N == 1:
        return IDAMAX
    if INCX == 1:
        DMAX = abs(DX_[oDX+1])
        for I in range(2, N + 1):
            XMAG = abs(DX_[oDX+I])
            if XMAG > DMAX:
                IDAMAX = I
                DMAX = XMAG
        return IDAMAX
    IX = 1
    if INCX < 0:
        IX = (-N + 1)*INCX + 1
    DMAX = abs(DX_[oDX+IX])
    IX = IX + INCX
    for I in range(2, N + 1):
        XMAG = abs(DX_[oDX+IX])
        if XMAG > DMAX:
            IDAMAX = I
            DMAX = XMAG
        IX = IX + INCX
    return IDAMAX
