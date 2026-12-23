from .._rt import _io

def dprin(_LUN, _NUM1, _KPRINT, _IP, _EXACT, _RESULT, _ABSERR, _NEVAL, _IERV, _LIERV):
    """Subsidiary to CDQAG, CDQAG, CDQAGI, CDQAGP, CDQAGS, CDQAWC, CDQAWF, CDQAWO, CDQAWS, and CDQNG."""
    LUN = _LUN[0][_LUN[1]]
    NUM1 = _NUM1[0][_NUM1[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IP = _IP[0][_IP[1]]
    EXACT = _EXACT[0][_EXACT[1]]
    RESULT = _RESULT[0][_RESULT[1]]
    ABSERR = _ABSERR[0][_ABSERR[1]]
    NEVAL = _NEVAL[0][_NEVAL[1]]
    LIERV = _LIERV[0][_LIERV[1]]
    ERROR = 0.0
    IER = K = 0
    IERV_, oIERV_ = _IERV
    oIERV = oIERV_ - 1
    IER = IERV_[oIERV+1]
    ERROR = abs(EXACT - RESULT)
    if KPRINT >= 2:
        if IP == 1:
            if KPRINT >= 3:
                _io.write(LUN, "' TEST ON IER = ', I2, ' PASSED'", [NUM1])
        else:
            _io.write(LUN, "' TEST ON IER = ', I1, ' FAILED.'", [NUM1])
            if NUM1 == 0:
                _io.write(LUN, "' WE MUST HAVE IER = 0, ERROR.LE.ABSERR AND ABSERR.LE',           '.MAX(EPSABS,EPSREL*ABS(EXACT))'", [])
            if NUM1 > 0:
                _io.write(LUN, "' WE MUST HAVE IER = ', I1", [NUM1])
            if LIERV > 1:
                _io.write(LUN, "' OR IER =     ', 8(I1,2X)", [*[_x for K_i in range(2, LIERV + 1) for _x in [IERV_[oIERV+K_i]]]])
            if NUM1 == 6:
                _io.write(LUN, "' RESULT, ABSERR, NEVAL AND EVENTUALLY LAST SHOULD BE',           ' ZERO'", [])
            _io.write(LUN, "' WE HAVE   '", [])
            _io.write(LUN, "7X, 'EXACT', 11X, 'RESULT', 6X, 'ERROR', 4X, 'ABSERR',            4X, 'IER     NEVAL', /, ' ', 42X,                                 '(EST.ERR.)(FLAG)(NO F-EVAL)'", [])
            if NUM1 != 5:
                _io.write(LUN, "' ', 2(D15.7,1X), 2(D9.2,1X), I4, 4X, I6", [EXACT, RESULT, ERROR, ABSERR, IER, NEVAL])
            else:
                _io.write(LUN, "5X, 'INFINITY', 4X, D15.7, 11X, D9.2, I5, 4X, I6", [RESULT, ABSERR, IER, NEVAL])
    return
