from .._rt import _drange

TWO = 2.0
ZERO = 0.0

def drotm(_N, _DX, _INCX, _DY, _INCY, _DPARAM):
    """Apply a modified Givens transformation."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    DFLAG = DH12 = DH22 = Z = DH11 = DH21 = W = 0.0
    NSTEPS = I = KX = KY = 0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    DY_, oDY_ = _DY
    oDY = oDY_ - 1
    DPARAM_, oDPARAM_ = _DPARAM
    oDPARAM = oDPARAM_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            DFLAG = DPARAM_[oDPARAM+1]
            if N <= 0 or DFLAG + TWO == ZERO:
                return
            if INCX == INCY and INCX > 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        NSTEPS = N*INCX
                        _t3 = DFLAG
                        if _t3 < 0:
                            _p2 = 50
                            continue
                        if _t3 == 0:
                            _p2 = 10
                            continue
                        _p2 = 30
                        continue
                    if _p2 == 10:
                        DH12 = DPARAM_[oDPARAM+4]
                        DH21 = DPARAM_[oDPARAM+3]
                        for I in _drange(1, NSTEPS, INCX):
                            W = DX_[oDX+I]
                            Z = DY_[oDY+I]
                            DX_[oDX+I] = W + Z*DH12
                            DY_[oDY+I] = W*DH21 + Z
                        return
                    if _p2 == 30:
                        DH11 = DPARAM_[oDPARAM+2]
                        DH22 = DPARAM_[oDPARAM+5]
                        for I in _drange(1, NSTEPS, INCX):
                            W = DX_[oDX+I]
                            Z = DY_[oDY+I]
                            DX_[oDX+I] = W*DH11 + Z
                            DY_[oDY+I] = -W + DH22*Z
                        return
                    if _p2 == 50:
                        DH11 = DPARAM_[oDPARAM+2]
                        DH12 = DPARAM_[oDPARAM+4]
                        DH21 = DPARAM_[oDPARAM+3]
                        DH22 = DPARAM_[oDPARAM+5]
                        for I in _drange(1, NSTEPS, INCX):
                            W = DX_[oDX+I]
                            Z = DY_[oDY+I]
                            DX_[oDX+I] = W*DH11 + Z*DH12
                            DY_[oDY+I] = W*DH21 + Z*DH22
                        return
                    break
            KX = 1
            KY = 1
            if INCX < 0:
                KX = 1 + (1 - N)*INCX
            if INCY < 0:
                KY = 1 + (1 - N)*INCY
            _t4 = DFLAG
            if _t4 < 0:
                _p1 = 120
                continue
            if _t4 == 0:
                _p1 = 80
                continue
            _p1 = 100
            continue
        if _p1 == 80:
            DH12 = DPARAM_[oDPARAM+4]
            DH21 = DPARAM_[oDPARAM+3]
            for I in range(1, N + 1):
                W = DX_[oDX+KX]
                Z = DY_[oDY+KY]
                DX_[oDX+KX] = W + Z*DH12
                DY_[oDY+KY] = W*DH21 + Z
                KX = KX + INCX
                KY = KY + INCY
            return
        if _p1 == 100:
            DH11 = DPARAM_[oDPARAM+2]
            DH22 = DPARAM_[oDPARAM+5]
            for I in range(1, N + 1):
                W = DX_[oDX+KX]
                Z = DY_[oDY+KY]
                DX_[oDX+KX] = W*DH11 + Z
                DY_[oDY+KY] = -W + DH22*Z
                KX = KX + INCX
                KY = KY + INCY
            return
        if _p1 == 120:
            DH11 = DPARAM_[oDPARAM+2]
            DH12 = DPARAM_[oDPARAM+4]
            DH21 = DPARAM_[oDPARAM+3]
            DH22 = DPARAM_[oDPARAM+5]
            for I in range(1, N + 1):
                W = DX_[oDX+KX]
                Z = DY_[oDY+KY]
                DX_[oDX+KX] = W*DH11 + Z*DH12
                DY_[oDY+KY] = W*DH21 + Z*DH22
                KX = KX + INCX
                KY = KY + INCY
            return
        break
