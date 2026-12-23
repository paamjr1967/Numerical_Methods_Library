from .._rt import cos, sin

def dqwgtf(_X, _OMEGA, _P2, _P3, _P4, _INTEGR):
    """This function subprogram is used together with the routine DQAWF and defines the WEIGHT function."""
    DQWGTF = 0.0
    X = _X[0][_X[1]]
    OMEGA = _OMEGA[0][_OMEGA[1]]
    P2 = _P2[0][_P2[1]]
    P3 = _P3[0][_P3[1]]
    P4 = _P4[0][_P4[1]]
    INTEGR = _INTEGR[0][_INTEGR[1]]
    OMX = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            OMX = OMEGA*X
            _t2 = INTEGR
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 20
                continue
            _p1 = 10
        if _p1 == 10:
            DQWGTF = cos(OMX)
            return DQWGTF
        if _p1 == 20:
            DQWGTF = sin(OMX)
            return DQWGTF
        break
    return DQWGTF
