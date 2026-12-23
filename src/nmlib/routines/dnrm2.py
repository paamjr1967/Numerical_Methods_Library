from .._rt import _drange, sqrt

CUTLO = 8.232e-11
CUTHI = 1.304e+19
ZERO = 0.0
ONE = 1.0

def dnrm2(_N, _DX, _INCX):
    """Compute the Euclidean length (L2 norm) of a vector."""
    DNRM2 = 0.0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    NEXT = NN = I = J = 0
    HITEST = SUM = XMAX = 0.0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if not N > 0:
                DNRM2 = ZERO
                return DNRM2
            NEXT = 30
            SUM = ZERO
            NN = N*INCX
            I = 1
            _p1 = 20
        if _p1 == 20:
            _p1 = NEXT
            continue
            _p1 = 30
        if _p1 == 30:
            if abs(DX_[oDX+I]) > CUTLO:
                _p1 = 85
                continue
            NEXT = 50
            XMAX = ZERO
            _p1 = 50
        if _p1 == 50:
            if DX_[oDX+I] == ZERO:
                _p1 = 200
                continue
            if abs(DX_[oDX+I]) > CUTLO:
                _p1 = 85
                continue
            NEXT = 70
            _p1 = 105
            continue
        if _p1 == 100:
            I = J
            NEXT = 110
            SUM = SUM/DX_[oDX+I]/DX_[oDX+I]
            _p1 = 105
        if _p1 == 105:
            XMAX = abs(DX_[oDX+I])
            _p1 = 115
            continue
        if _p1 == 70:
            if abs(DX_[oDX+I]) > CUTLO:
                _p1 = 75
                continue
            _p1 = 110
        if _p1 == 110:
            if not abs(DX_[oDX+I]) <= XMAX:
                SUM = ONE + SUM*(XMAX/DX_[oDX+I])**2
                XMAX = abs(DX_[oDX+I])
                _p1 = 200
                continue
            _p1 = 115
        if _p1 == 115:
            SUM = SUM + (DX_[oDX+I]/XMAX)**2
            _p1 = 200
            continue
        if _p1 == 75:
            SUM = SUM*XMAX*XMAX
            _p1 = 85
        if _p1 == 85:
            HITEST = CUTHI/N
            _r2 = _drange(I, NN, INCX)
            for J in _r2:
                if abs(DX_[oDX+J]) >= HITEST:
                    _p1 = 100
                    _j = 100
                    break
                SUM = SUM + DX_[oDX+J]**2
            else: J = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            DNRM2 = sqrt(SUM)
            return DNRM2
        if _p1 == 200:
            I = I + INCX
            if I <= NN:
                _p1 = 20
                continue
            DNRM2 = XMAX*sqrt(SUM)
            return DNRM2
        break
    return DNRM2
