from .._rt import _drange, _imod

def saxpy(_N, _SA, _SX, _INCX, _SY, _INCY):
    """Compute a constant times a vector plus a vector."""
    N = _N[0][_N[1]]
    SA = _SA[0][_SA[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    IX = IY = I = M = MP1 = NS = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    SY_, oSY_ = _SY
    oSY = oSY_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if N <= 0 or SA == 0.0:
                return
            if INCX == INCY:
                _t2 = INCX - 1
                if _t2 < 0:
                    _p1 = 5
                    continue
                if _t2 == 0:
                    _p1 = 20
                    continue
                _p1 = 60
                continue
            _p1 = 5
        if _p1 == 5:
            IX = 1
            IY = 1
            if INCX < 0:
                IX = (-N + 1)*INCX + 1
            if INCY < 0:
                IY = (-N + 1)*INCY + 1
            for I in range(1, N + 1):
                SY_[oSY+IY] = SY_[oSY+IY] + SA*SX_[oSX+IX]
                IX = IX + INCX
                IY = IY + INCY
            return
        if _p1 == 20:
            M = _imod(N, 4)
            if M != 0:
                for I in range(1, M + 1):
                    SY_[oSY+I] = SY_[oSY+I] + SA*SX_[oSX+I]
                if N < 4:
                    return
            MP1 = M + 1
            for I in range(MP1, N + 1, 4):
                SY_[oSY+I] = SY_[oSY+I] + SA*SX_[oSX+I]
                SY_[oSY+I+1] = SY_[oSY+I+1] + SA*SX_[oSX+I+1]
                SY_[oSY+I+2] = SY_[oSY+I+2] + SA*SX_[oSX+I+2]
                SY_[oSY+I+3] = SY_[oSY+I+3] + SA*SX_[oSX+I+3]
            return
        if _p1 == 60:
            NS = N*INCX
            for I in _drange(1, NS, INCX):
                SY_[oSY+I] = SA*SX_[oSX+I] + SY_[oSY+I]
            return
        break
