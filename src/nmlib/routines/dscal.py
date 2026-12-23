from .._rt import _imod

def dscal(_N, _DA, _DX, _INCX):
    """Multiply a vector by a constant."""
    N = _N[0][_N[1]]
    DA = _DA[0][_DA[1]]
    INCX = _INCX[0][_INCX[1]]
    I = IX = M = MP1 = 0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    if N <= 0:
        return
    if INCX != 1:
        IX = 1
        if INCX < 0:
            IX = (-N + 1)*INCX + 1
        for I in range(1, N + 1):
            DX_[oDX+IX] = DA*DX_[oDX+IX]
            IX = IX + INCX
        return
    M = _imod(N, 5)
    if M != 0:
        for I in range(1, M + 1):
            DX_[oDX+I] = DA*DX_[oDX+I]
        if N < 5:
            return
    MP1 = M + 1
    for I in range(MP1, N + 1, 5):
        DX_[oDX+I] = DA*DX_[oDX+I]
        DX_[oDX+I+1] = DA*DX_[oDX+I+1]
        DX_[oDX+I+2] = DA*DX_[oDX+I+2]
        DX_[oDX+I+3] = DA*DX_[oDX+I+3]
        DX_[oDX+I+4] = DA*DX_[oDX+I+4]
    return
