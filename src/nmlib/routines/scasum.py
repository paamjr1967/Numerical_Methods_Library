def scasum(_N, _CX, _INCX):
    """Compute the sum of the magnitudes of the real and imaginary elements of a complex vector."""
    SCASUM = 0.0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    I = IX = 0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    SCASUM = 0.0
    if N <= 0:
        return SCASUM
    if INCX == 1:
        for I in range(1, N + 1):
            SCASUM = SCASUM + abs(CX_[oCX+I].real) + abs(CX_[oCX+I].imag)
        return SCASUM
    IX = 1
    if INCX < 0:
        IX = (-N + 1)*INCX + 1
    for I in range(1, N + 1):
        SCASUM = SCASUM + abs(CX_[oCX+IX].real) + abs(CX_[oCX+IX].imag)
        IX = IX + INCX
    return SCASUM
