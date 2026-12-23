from .._rt import _drange, _imod

def icopy(_N, _IX, _INCX, _IY, _INCY):
    """Copy a vector."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    IIX = IIY = I = M = MP1 = NS = 0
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
                IIX = (-N + 1)*INCX + 1
            if INCY < 0:
                IIY = (-N + 1)*INCY + 1
            for I in range(1, N + 1):
                IY_[oIY+IIY] = IX_[oIX+IIX]
                IIX = IIX + INCX
                IIY = IIY + INCY
            return
        if _p1 == 20:
            M = _imod(N, 7)
            if M != 0:
                for I in range(1, M + 1):
                    IY_[oIY+I] = IX_[oIX+I]
                if N < 7:
                    return
            MP1 = M + 1
            for I in range(MP1, N + 1, 7):
                IY_[oIY+I] = IX_[oIX+I]
                IY_[oIY+I+1] = IX_[oIX+I+1]
                IY_[oIY+I+2] = IX_[oIX+I+2]
                IY_[oIY+I+3] = IX_[oIX+I+3]
                IY_[oIY+I+4] = IX_[oIX+I+4]
                IY_[oIY+I+5] = IX_[oIX+I+5]
                IY_[oIY+I+6] = IX_[oIX+I+6]
            return
        if _p1 == 60:
            NS = N*INCX
            for I in _drange(1, NS, INCX):
                IY_[oIY+I] = IX_[oIX+I]
            return
        break
