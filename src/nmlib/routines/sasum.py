from .._rt import _imod

def sasum(_N, _SX, _INCX):
    """Compute the sum of the magnitudes of the elements of a vector."""
    SASUM = 0.0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    I = IX = M = MP1 = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    SASUM = 0.0
    if N <= 0:
        return SASUM
    if INCX != 1:
        IX = 1
        if INCX < 0:
            IX = (-N + 1)*INCX + 1
        for I in range(1, N + 1):
            SASUM = SASUM + abs(SX_[oSX+IX])
            IX = IX + INCX
        return SASUM
    M = _imod(N, 6)
    if M != 0:
        for I in range(1, M + 1):
            SASUM = SASUM + abs(SX_[oSX+I])
        if N < 6:
            return SASUM
    MP1 = M + 1
    for I in range(MP1, N + 1, 6):
        SASUM = SASUM + abs(SX_[oSX+I]) + abs(SX_[oSX+I+1]) + abs(SX_[oSX+I+2]) + abs(SX_[oSX+I+3]) + abs(SX_[oSX+I+4]) + abs(SX_[oSX+I+5])
    return SASUM
