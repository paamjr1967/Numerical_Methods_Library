from .._rt import _drange

ZERO = 0.0
TWO = 2.0

def srotm(_N, _SX, _INCX, _SY, _INCY, _SPARAM):
    """Apply a modified Givens transformation."""
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    SFLAG = SH12 = SH21 = W = Z = SH11 = SH22 = 0.0
    NSTEPS = I = KX = KY = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    SY_, oSY_ = _SY
    oSY = oSY_ - 1
    SPARAM_, oSPARAM_ = _SPARAM
    oSPARAM = oSPARAM_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            SFLAG = SPARAM_[oSPARAM+1]
            if N <= 0 or SFLAG + TWO == ZERO:
                return
            if INCX == INCY and INCX > 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        NSTEPS = N*INCX
                        _t3 = SFLAG
                        if _t3 < 0:
                            _p2 = 50
                            continue
                        if _t3 == 0:
                            _p2 = 10
                            continue
                        _p2 = 30
                        continue
                    if _p2 == 10:
                        SH12 = SPARAM_[oSPARAM+4]
                        SH21 = SPARAM_[oSPARAM+3]
                        for I in _drange(1, NSTEPS, INCX):
                            W = SX_[oSX+I]
                            Z = SY_[oSY+I]
                            SX_[oSX+I] = W + Z*SH12
                            SY_[oSY+I] = W*SH21 + Z
                        return
                    if _p2 == 30:
                        SH11 = SPARAM_[oSPARAM+2]
                        SH22 = SPARAM_[oSPARAM+5]
                        for I in _drange(1, NSTEPS, INCX):
                            W = SX_[oSX+I]
                            Z = SY_[oSY+I]
                            SX_[oSX+I] = W*SH11 + Z
                            SY_[oSY+I] = -W + SH22*Z
                        return
                    if _p2 == 50:
                        SH11 = SPARAM_[oSPARAM+2]
                        SH12 = SPARAM_[oSPARAM+4]
                        SH21 = SPARAM_[oSPARAM+3]
                        SH22 = SPARAM_[oSPARAM+5]
                        for I in _drange(1, NSTEPS, INCX):
                            W = SX_[oSX+I]
                            Z = SY_[oSY+I]
                            SX_[oSX+I] = W*SH11 + Z*SH12
                            SY_[oSY+I] = W*SH21 + Z*SH22
                        return
                    break
            KX = 1
            KY = 1
            if INCX < 0:
                KX = 1 + (1 - N)*INCX
            if INCY < 0:
                KY = 1 + (1 - N)*INCY
            _t4 = SFLAG
            if _t4 < 0:
                _p1 = 120
                continue
            if _t4 == 0:
                _p1 = 80
                continue
            _p1 = 100
            continue
        if _p1 == 80:
            SH12 = SPARAM_[oSPARAM+4]
            SH21 = SPARAM_[oSPARAM+3]
            for I in range(1, N + 1):
                W = SX_[oSX+KX]
                Z = SY_[oSY+KY]
                SX_[oSX+KX] = W + Z*SH12
                SY_[oSY+KY] = W*SH21 + Z
                KX = KX + INCX
                KY = KY + INCY
            return
        if _p1 == 100:
            SH11 = SPARAM_[oSPARAM+2]
            SH22 = SPARAM_[oSPARAM+5]
            for I in range(1, N + 1):
                W = SX_[oSX+KX]
                Z = SY_[oSY+KY]
                SX_[oSX+KX] = W*SH11 + Z
                SY_[oSY+KY] = -W + SH22*Z
                KX = KX + INCX
                KY = KY + INCY
            return
        if _p1 == 120:
            SH11 = SPARAM_[oSPARAM+2]
            SH12 = SPARAM_[oSPARAM+4]
            SH21 = SPARAM_[oSPARAM+3]
            SH22 = SPARAM_[oSPARAM+5]
            for I in range(1, N + 1):
                W = SX_[oSX+KX]
                Z = SY_[oSY+KY]
                SX_[oSX+KX] = W*SH11 + Z*SH12
                SY_[oSY+KY] = W*SH21 + Z*SH22
                KX = KX + INCX
                KY = KY + INCY
            return
        break
