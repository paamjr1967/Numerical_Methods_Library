from .._rt import _pow, log

def dqwgts(_X, _A, _B, _ALFA, _BETA, _INTEGR):
    """This function subprogram is used together with the routine DQAWS and defines the WEIGHT function."""
    DQWGTS = 0.0
    X = _X[0][_X[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    ALFA = _ALFA[0][_ALFA[1]]
    BETA = _BETA[0][_BETA[1]]
    INTEGR = _INTEGR[0][_INTEGR[1]]
    BMX = XMA = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            XMA = X - A
            BMX = B - X
            DQWGTS = _pow(XMA, ALFA)*_pow(BMX, BETA)
            _t2 = INTEGR
            if _t2 == 1:
                _p1 = 40
                continue
            if _t2 == 2:
                _p1 = 10
                continue
            if _t2 == 3:
                _p1 = 20
                continue
            if _t2 == 4:
                _p1 = 30
                continue
            _p1 = 10
        if _p1 == 10:
            DQWGTS = DQWGTS*log(XMA)
            _p1 = 40
            continue
        if _p1 == 20:
            DQWGTS = DQWGTS*log(BMX)
            _p1 = 40
            continue
        if _p1 == 30:
            DQWGTS = DQWGTS*log(XMA)*log(BMX)
            _p1 = 40
        if _p1 == 40:
            return DQWGTS
        break
    return DQWGTS
