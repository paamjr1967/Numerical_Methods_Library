def isamax(_N, _SX, _INCX):
    """Find the smallest index of that component of a vector having the maximum magnitude."""
    ISAMAX = 0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    SMAX = XMAG = 0.0
    I = IX = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    ISAMAX = 0
    if N <= 0:
        return ISAMAX
    ISAMAX = 1
    if N == 1:
        return ISAMAX
    if INCX == 1:
        SMAX = abs(SX_[oSX+1])
        for I in range(2, N + 1):
            XMAG = abs(SX_[oSX+I])
            if XMAG > SMAX:
                ISAMAX = I
                SMAX = XMAG
        return ISAMAX
    IX = 1
    if INCX < 0:
        IX = (-N + 1)*INCX + 1
    SMAX = abs(SX_[oSX+IX])
    IX = IX + INCX
    for I in range(2, N + 1):
        XMAG = abs(SX_[oSX+IX])
        if XMAG > SMAX:
            ISAMAX = I
            SMAX = XMAG
        IX = IX + INCX
    return ISAMAX
