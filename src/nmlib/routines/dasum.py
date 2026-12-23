from .._rt import _imod

def dasum(_N, _DX, _INCX):
    """Compute the sum of the magnitudes of the elements of a vector."""
    DASUM = 0.0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    I = IX = M = MP1 = 0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    DASUM = 0.0
    if N <= 0:
        return DASUM
    if INCX != 1:
        IX = 1
        if INCX < 0:
            IX = (-N + 1)*INCX + 1
        for I in range(1, N + 1):
            DASUM = DASUM + abs(DX_[oDX+IX])
            IX = IX + INCX
        return DASUM
    M = _imod(N, 6)
    if M != 0:
        for I in range(1, M + 1):
            DASUM = DASUM + abs(DX_[oDX+I])
        if N < 6:
            return DASUM
    MP1 = M + 1
    for I in range(MP1, N + 1, 6):
        DASUM = DASUM + abs(DX_[oDX+I]) + abs(DX_[oDX+I+1]) + abs(DX_[oDX+I+2]) + abs(DX_[oDX+I+3]) + abs(DX_[oDX+I+4]) + abs(DX_[oDX+I+5])
    return DASUM
