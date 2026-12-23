from .._rt import _io, sqrt
from .cprin import cprin
from .f1g import f1g
from .f2g import f2g
from .f3g import f3g
from ..routines.qag import qag
from ..routines.r1mach import r1mach

EXACT1 = 1.154700538379252
EXACT2 = 0.11780972450996172
EXACT3 = 18.55802
PI = 3.141592653589793

def cqag(_LUN, _KPRINT, _IPASS):
    """Quick check for QAG."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ABSERR_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    LAST_ = [0]
    NEVAL_ = [0]
    A = B = EPMACH = EPSABS = EPSREL = ERROR = UFLOW = 0.0
    IP = KEY = LENW = LIMIT = 0
    WORK = [0.0]*700
    IWORK = [0]*400
    IERV = [0]*302
    if KPRINT >= 2:
        _io.write(LUN, "('1QAG QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    LIMIT = 100
    LENW = LIMIT*4
    EPSABS = 0.0
    EPMACH = r1mach(([4], 0))
    KEY = 6
    EPSREL = max(sqrt(EPMACH), 1e-08)
    A = 0.0
    B = 1.0
    qag(f1g, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), ([KEY], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    ERROR = abs(EXACT1 - RESULT_[0])
    if IER_[0] == 0 and ERROR <= ABSERR_[0] and ABSERR_[0] <= EPSREL*abs(EXACT1):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LIMIT = 1
    LENW = LIMIT*4
    B = PI*2.0
    qag(f2g, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), ([KEY], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT2], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    UFLOW = r1mach(([1], 0))
    LIMIT = 100
    LENW = LIMIT*4
    qag(f2g, ([A], 0), ([B], 0), ([UFLOW], 0), ([0.0], 0), ([KEY], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 1
    IP = 0
    if IER_[0] == 2 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([2], 0), _KPRINT, ([IP], 0), ([EXACT2], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([2], 0))
    B = 1.0
    qag(f3g, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), ([1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 1
    IP = 0
    if IER_[0] == 3 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([3], 0), _KPRINT, ([IP], 0), ([EXACT3], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([2], 0))
    LENW = 1
    qag(f1g, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), ([KEY], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6 and RESULT_[0] == 0.0 and ABSERR_[0] == 0.0 and NEVAL_[0] == 0 and LAST_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CQAG FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CQAG PASSED'/)", [])
    return
