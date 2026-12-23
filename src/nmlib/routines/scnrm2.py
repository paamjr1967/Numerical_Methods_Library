from .._rt import _drange, sqrt

CUTLO = 4.441e-16
CUTHI = 1.304e+19
ZERO = 0.0
ONE = 1.0

def scnrm2(_N, _CX, _INCX):
    """Compute the unitary norm of a complex vector."""
    SCNRM2 = 0.0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    IMAG = SCALE = False
    NEXT = NN = I = 0
    HITEST = SUM = XMAX = ABSX = 0.0
    CX_, oCX_ = _CX
    oCX = oCX_ - 1
    if not N > 0:
        SCNRM2 = ZERO
        return SCNRM2
    NEXT = 30
    SUM = ZERO
    NN = N*INCX
    for I in _drange(1, NN, INCX):
        _p1 = 0
        while True:
            if _p1 == 0:
                ABSX = abs(CX_[oCX+I].real)
                IMAG = False
                _p1 = NEXT
                continue
                _p1 = 30
            if _p1 == 30:
                if ABSX > CUTLO:
                    _p1 = 85
                    continue
                NEXT = 50
                SCALE = False
                _p1 = 50
            if _p1 == 50:
                if ABSX == ZERO:
                    _p1 = 200
                    continue
                if ABSX > CUTLO:
                    _p1 = 85
                    continue
                NEXT = 70
                _p1 = 105
                continue
            if _p1 == 100:
                NEXT = 110
                SUM = SUM/ABSX/ABSX
                _p1 = 105
            if _p1 == 105:
                SCALE = True
                XMAX = ABSX
                _p1 = 115
                continue
            if _p1 == 70:
                if ABSX > CUTLO:
                    _p1 = 75
                    continue
                _p1 = 110
            if _p1 == 110:
                if not ABSX <= XMAX:
                    SUM = ONE + SUM*(XMAX/ABSX)**2
                    XMAX = ABSX
                    _p1 = 200
                    continue
                _p1 = 115
            if _p1 == 115:
                SUM = SUM + (ABSX/XMAX)**2
                _p1 = 200
                continue
            if _p1 == 75:
                SUM = SUM*XMAX*XMAX
                _p1 = 85
            if _p1 == 85:
                NEXT = 90
                SCALE = False
                HITEST = CUTHI/N
                _p1 = 90
            if _p1 == 90:
                if ABSX >= HITEST:
                    _p1 = 100
                    continue
                SUM = SUM + ABSX*ABSX
                _p1 = 200
            if _p1 == 200:
                if not IMAG:
                    ABSX = abs(CX_[oCX+I].imag)
                    IMAG = True
                    _p1 = NEXT
                    continue
            break
    SCNRM2 = sqrt(SUM)
    if SCALE:
        SCNRM2 = SCNRM2*XMAX
    return SCNRM2
