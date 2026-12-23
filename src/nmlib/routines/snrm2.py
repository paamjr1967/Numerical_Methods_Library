from .._rt import _drange, sqrt

CUTLO = 4.441e-16
CUTHI = 1.304e+19
ZERO = 0.0
ONE = 1.0

def snrm2(_N, _SX, _INCX):
    """Compute the Euclidean length (L2 norm) of a vector."""
    SNRM2 = 0.0
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    NEXT = NN = I = J = 0
    HITEST = SUM = XMAX = 0.0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if not N > 0:
                SNRM2 = ZERO
                return SNRM2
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
            if abs(SX_[oSX+I]) > CUTLO:
                _p1 = 85
                continue
            NEXT = 50
            XMAX = ZERO
            _p1 = 50
        if _p1 == 50:
            if SX_[oSX+I] == ZERO:
                _p1 = 200
                continue
            if abs(SX_[oSX+I]) > CUTLO:
                _p1 = 85
                continue
            NEXT = 70
            _p1 = 105
            continue
        if _p1 == 100:
            I = J
            NEXT = 110
            SUM = SUM/SX_[oSX+I]/SX_[oSX+I]
            _p1 = 105
        if _p1 == 105:
            XMAX = abs(SX_[oSX+I])
            _p1 = 115
            continue
        if _p1 == 70:
            if abs(SX_[oSX+I]) > CUTLO:
                _p1 = 75
                continue
            _p1 = 110
        if _p1 == 110:
            if not abs(SX_[oSX+I]) <= XMAX:
                SUM = ONE + SUM*(XMAX/SX_[oSX+I])**2
                XMAX = abs(SX_[oSX+I])
                _p1 = 200
                continue
            _p1 = 115
        if _p1 == 115:
            SUM = SUM + (SX_[oSX+I]/XMAX)**2
            _p1 = 200
            continue
        if _p1 == 75:
            SUM = SUM*XMAX*XMAX
            _p1 = 85
        if _p1 == 85:
            HITEST = CUTHI/N
            _r2 = _drange(I, NN, INCX)
            for J in _r2:
                if abs(SX_[oSX+J]) >= HITEST:
                    _p1 = 100
                    _j = 100
                    break
                SUM = SUM + SX_[oSX+J]**2
            else: J = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            SNRM2 = sqrt(SUM)
            return SNRM2
        if _p1 == 200:
            I = I + INCX
            if I <= NN:
                _p1 = 20
                continue
            SNRM2 = XMAX*sqrt(SUM)
            return SNRM2
        break
    return SNRM2
