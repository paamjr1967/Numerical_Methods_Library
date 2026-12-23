from .._rt import _imod

def sscal(_N, _SA, _SX, _INCX):
    """Multiply a vector by a constant."""
    N = _N[0][_N[1]]
    SA = _SA[0][_SA[1]]
    INCX = _INCX[0][_INCX[1]]
    I = IX = M = MP1 = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    if N <= 0:
        return
    if INCX != 1:
        IX = 1
        if INCX < 0:
            IX = (-N + 1)*INCX + 1
        for I in range(1, N + 1):
            SX_[oSX+IX] = SA*SX_[oSX+IX]
            IX = IX + INCX
        return
    M = _imod(N, 5)
    if M != 0:
        for I in range(1, M + 1):
            SX_[oSX+I] = SA*SX_[oSX+I]
        if N < 5:
            return
    MP1 = M + 1
    for I in range(MP1, N + 1, 5):
        SX_[oSX+I] = SA*SX_[oSX+I]
        SX_[oSX+I+1] = SA*SX_[oSX+I+1]
        SX_[oSX+I+2] = SA*SX_[oSX+I+2]
        SX_[oSX+I+3] = SA*SX_[oSX+I+3]
        SX_[oSX+I+4] = SA*SX_[oSX+I+4]
    return
