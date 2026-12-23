from .._rt import _io
from .devchk import devchk
from .deverk import deverk
from .devpck import devpck

def dpchq1(_LUN, _KPRINT, _IPASS):
    """Test the PCHIP evaluators DCHFDV, DCHFEV, DPCHFD, DPCHFE."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    FAIL_ = [False]
    I1 = I2 = I3 = I4 = I5 = I6 = I7 = I8 = I9 = IFAIL = NPTS = 0
    WORK = [0.0]*4300
    if KPRINT >= 2:
        _io.write(LUN, "'1'/' ------------ DPCHIP QUICK CHECK OUTPUT',                    ' ------------' //20X,'( KPRINT =',I2,' )'", [KPRINT])
    IFAIL = 0
    NPTS = 1000
    I1 = 1 + NPTS
    I2 = I1 + NPTS
    I3 = I2 + NPTS
    devchk(_LUN, _KPRINT, ([NPTS], 0), (WORK, 0), (WORK, I1-1), (WORK, I2-1), (WORK, I3-1), (FAIL_, 0))
    if FAIL_[0]:
        IFAIL = IFAIL + 1
    I1 = 1 + 10
    I2 = I1 + 10
    I3 = I2 + 100
    I4 = I3 + 100
    I5 = I4 + 100
    I6 = I5 + 51
    I7 = I6 + 51
    I8 = I7 + 51
    I9 = I8 + 51
    devpck(_LUN, _KPRINT, (WORK, 0), (WORK, I1-1), (WORK, I2-1), (WORK, I3-1), (WORK, I4-1), (WORK, I5-1), (WORK, I6-1), (WORK, I7-1), (WORK, I8-1), (WORK, I9-1), (FAIL_, 0))
    if FAIL_[0]:
        IFAIL = IFAIL + 2
    deverk(_LUN, _KPRINT, (FAIL_, 0))
    if FAIL_[0]:
        IFAIL = IFAIL + 4
    if KPRINT >= 2 and IFAIL != 0:
        _io.write(LUN, "/' *** TROUBLE ***',I5,' EVALUATION TESTS FAILED.'", [IFAIL])
    if IFAIL == 0:
        IPASS_[oIPASS] = 1
        if KPRINT >= 2:
            _io.write(LUN, "/' ------------ DPCHIP PASSED  ALL EVALUATION TESTS',             ' ------------'", [])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 1:
            _io.write(LUN, "/' ************ DPCHIP FAILED SOME EVALUATION TESTS',             ' ************'", [])
    return
