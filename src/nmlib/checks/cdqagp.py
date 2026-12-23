from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from .df1p import df1p
from .df2p import df2p
from .df3p import df3p
from .df4p import df4p
from .dprin import dprin
from ..routines.dqagp import dqagp

EXACT1 = 4.285277667368085
EXACT2 = 0.00909864525656
EXACT3 = 3.141592653589793
P1 = 0.1428571428571428
P2 = 0.6666666666666667

def cdqagp(_LUN, _KPRINT, _IPASS):
    """Quick check for DQAGP."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ABSERR_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    LAST_ = [0]
    NEVAL_ = [0]
    A = B = EPMACH = EPSABS = EPSREL = ERROR = OFLOW = UFLOW = 0.0
    IP = LENIW = LENW = LIMIT = NPTS2 = 0
    POINTS = [0.0]*305
    WORK = [0.0]*705
    IWORK = [0]*505
    IERV = [0]*304
    if KPRINT >= 2:
        _io.write(LUN, "('1DQAGP QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    NPTS2 = 4
    LIMIT = 100
    LENIW = LIMIT*2 + NPTS2
    LENW = LIMIT*4 + NPTS2
    EPSABS = 0.0
    EPMACH = d1mach(([4], 0))
    EPSREL = max(sqrt(EPMACH), 1e-08)
    A = 0.0
    B = 1.0
    POINTS[0] = P1
    POINTS[1] = P2
    dqagp(df1p, ([A], 0), ([B], 0), ([NPTS2], 0), (POINTS, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    ERROR = abs(RESULT_[0] - EXACT1)
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 0 and ERROR <= EPSREL*abs(EXACT1):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LENIW = 10
    LENW = LENIW*2 - NPTS2
    dqagp(df1p, ([A], 0), ([B], 0), ([NPTS2], 0), (POINTS, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    NPTS2 = 3
    POINTS[0] = 0.1
    LENIW = LIMIT*2 + NPTS2
    LENW = LIMIT*4 + NPTS2
    UFLOW = d1mach(([1], 0))
    A = 0.1
    dqagp(df2p, ([A], 0), ([B], 0), ([NPTS2], 0), (POINTS, 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IERV[3] = 3
    IP = 0
    if IER_[0] == 2 or IER_[0] == 4 or IER_[0] == 1 or IER_[0] == 3:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([2], 0), _KPRINT, ([IP], 0), ([EXACT2], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([4], 0))
    NPTS2 = 2
    LENIW = LIMIT*2 + NPTS2
    LENW = LIMIT*4 + NPTS2
    A = 0.0
    B = 5.0
    dqagp(df3p, ([A], 0), ([B], 0), ([NPTS2], 0), (POINTS, 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IERV[3] = 2
    IP = 0
    if IER_[0] == 3 or IER_[0] == 4 or IER_[0] == 1 or IER_[0] == 2:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([3], 0), _KPRINT, ([IP], 0), ([EXACT3], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([4], 0))
    B = 1.0
    dqagp(df4p, ([A], 0), ([B], 0), ([NPTS2], 0), (POINTS, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 5:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    OFLOW = d1mach(([2], 0))
    dprin(_LUN, ([5], 0), _KPRINT, ([IP], 0), ([OFLOW], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    NPTS2 = 5
    LENIW = LIMIT*2 + NPTS2
    LENW = LIMIT*4 + NPTS2
    POINTS[0] = P1
    POINTS[1] = P2
    POINTS[2] = 3.0
    dqagp(df1p, ([A], 0), ([B], 0), ([NPTS2], 0), (POINTS, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6 and RESULT_[0] == 0.0 and ABSERR_[0] == 0.0 and NEVAL_[0] == 0 and LAST_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CDQAGP FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CDQAGP PASSED'/)", [])
    return
