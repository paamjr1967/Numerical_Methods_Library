from .._rt import _drange, _imod

def iswap(_N, _IX, _INCX, _IY, _INCY):
    """Interchange two vectors."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    ITEMP1 = ITEMP2 = ITEMP3 = IIX = IIY = I = M = MP1 = NS = 0
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    IY_, oIY_ = _IY
    oIY = oIY_ - 1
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
            IIX = 1
            IIY = 1
            if INCX < 0:
                IIX = (1 - N)*INCX + 1
            if INCY < 0:
                IIY = (1 - N)*INCY + 1
            for I in range(1, N + 1):
                ITEMP1 = IX_[oIX+IIX]
                IX_[oIX+IIX] = IY_[oIY+IIY]
                IY_[oIY+IIY] = ITEMP1
                IIX = IIX + INCX
                IIY = IIY + INCY
            return
        if _p1 == 20:
            M = _imod(N, 3)
            if M != 0:
                for I in range(1, M + 1):
                    ITEMP1 = IX_[oIX+I]
                    IX_[oIX+I] = IY_[oIY+I]
                    IY_[oIY+I] = ITEMP1
                if N < 3:
                    return
            MP1 = M + 1
            for I in range(MP1, N + 1, 3):
                ITEMP1 = IX_[oIX+I]
                ITEMP2 = IX_[oIX+I+1]
                ITEMP3 = IX_[oIX+I+2]
                IX_[oIX+I] = IY_[oIY+I]
                IX_[oIX+I+1] = IY_[oIY+I+1]
                IX_[oIX+I+2] = IY_[oIY+I+2]
                IY_[oIY+I] = ITEMP1
                IY_[oIY+I+1] = ITEMP2
                IY_[oIY+I+2] = ITEMP3
            return
        if _p1 == 60:
            NS = N*INCX
            for I in _drange(1, NS, INCX):
                ITEMP1 = IX_[oIX+I]
                IX_[oIX+I] = IY_[oIY+I]
                IY_[oIY+I] = ITEMP1
            return
        break
