from .._rt import _drange, _imod

def dswap(_N, _DX, _INCX, _DY, _INCY):
    """Interchange two vectors."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    DTEMP1 = DTEMP2 = DTEMP3 = 0.0
    IX = IY = I = M = MP1 = NS = 0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    DY_, oDY_ = _DY
    oDY = oDY_ - 1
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
                DTEMP1 = DX_[oDX+IX]
                DX_[oDX+IX] = DY_[oDY+IY]
                DY_[oDY+IY] = DTEMP1
                IX = IX + INCX
                IY = IY + INCY
            return
        if _p1 == 20:
            M = _imod(N, 3)
            if M != 0:
                for I in range(1, M + 1):
                    DTEMP1 = DX_[oDX+I]
                    DX_[oDX+I] = DY_[oDY+I]
                    DY_[oDY+I] = DTEMP1
                if N < 3:
                    return
            MP1 = M + 1
            for I in range(MP1, N + 1, 3):
                DTEMP1 = DX_[oDX+I]
                DTEMP2 = DX_[oDX+I+1]
                DTEMP3 = DX_[oDX+I+2]
                DX_[oDX+I] = DY_[oDY+I]
                DX_[oDX+I+1] = DY_[oDY+I+1]
                DX_[oDX+I+2] = DY_[oDY+I+2]
                DY_[oDY+I] = DTEMP1
                DY_[oDY+I+1] = DTEMP2
                DY_[oDY+I+2] = DTEMP3
            return
        if _p1 == 60:
            NS = N*INCX
            for I in _drange(1, NS, INCX):
                DTEMP1 = DX_[oDX+I]
                DX_[oDX+I] = DY_[oDY+I]
                DY_[oDY+I] = DTEMP1
            return
        break
