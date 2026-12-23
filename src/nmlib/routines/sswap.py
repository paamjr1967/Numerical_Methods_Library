from .._rt import _drange, _imod

def sswap(_N, _SX, _INCX, _SY, _INCY):
    """Interchange two vectors."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    STEMP1 = STEMP2 = STEMP3 = 0.0
    IX = IY = I = M = MP1 = NS = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    SY_, oSY_ = _SY
    oSY = oSY_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if N <= 0:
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
                STEMP1 = SX_[oSX+IX]
                SX_[oSX+IX] = SY_[oSY+IY]
                SY_[oSY+IY] = STEMP1
                IX = IX + INCX
                IY = IY + INCY
            return
        if _p1 == 20:
            M = _imod(N, 3)
            if M != 0:
                for I in range(1, M + 1):
                    STEMP1 = SX_[oSX+I]
                    SX_[oSX+I] = SY_[oSY+I]
                    SY_[oSY+I] = STEMP1
                if N < 3:
                    return
            MP1 = M + 1
            for I in range(MP1, N + 1, 3):
                STEMP1 = SX_[oSX+I]
                STEMP2 = SX_[oSX+I+1]
                STEMP3 = SX_[oSX+I+2]
                SX_[oSX+I] = SY_[oSY+I]
                SX_[oSX+I+1] = SY_[oSY+I+1]
                SX_[oSX+I+2] = SY_[oSY+I+2]
                SY_[oSY+I] = STEMP1
                SY_[oSY+I+1] = STEMP2
                SY_[oSY+I+2] = STEMP3
            return
        if _p1 == 60:
            NS = N*INCX
            for I in _drange(1, NS, INCX):
                STEMP1 = SX_[oSX+I]
                SX_[oSX+I] = SY_[oSY+I]
                SY_[oSY+I] = STEMP1
            return
        break
