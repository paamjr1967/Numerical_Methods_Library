from .._rt import _io, sqrt
from .cprin import cprin
from ..routines.qagi import qagi
from ..routines.r1mach import r1mach
from .t0 import t0
from .t1 import t1
from .t2 import t2
from .t3 import t3
from .t4 import t4
from .t5 import t5

EXACT0 = 2.0
EXACT1 = 1.15470066904
EXACT2 = 0.00909864525656
EXACT3 = 3.141592653589793
EXACT4 = 1998.4914554328673

def cqagi(_LUN, _KPRINT, _IPASS):
    """Quick check for QAGI."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ABSERR_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    LAST_ = [0]
    NEVAL_ = [0]
    BOUND = EPMACH = EPSABS = EPSREL = ERROR = OFLOW = UFLOW = 0.0
    IP = LENW = LIMIT = INF = 0
    WORK = [0.0]*1100
    IWORK = [0]*500
    IERV = [0]*304
    if KPRINT >= 2:
        _io.write(LUN, "('1QAGI QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    LIMIT = 200
    LENW = LIMIT*4
    EPSABS = 0.0
    EPMACH = r1mach(([4], 0))
    EPSREL = max(sqrt(EPMACH), 1e-08)
    BOUND = 0.0
    INF = 1
    qagi(t0, ([BOUND], 0), ([INF], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    ERROR = abs(RESULT_[0] - EXACT0)
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 0 and ERROR <= ABSERR_[0] and ABSERR_[0] <= EPSREL*abs(EXACT0):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    qagi(t1, ([BOUND], 0), ([INF], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([1], 0), ([4], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    UFLOW = r1mach(([1], 0))
    qagi(t2, ([BOUND], 0), ([INF], 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IP = 0
    if IER_[0] == 2 or IER_[0] == 4 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([2], 0), _KPRINT, ([IP], 0), ([EXACT2], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([3], 0))
    qagi(t3, ([BOUND], 0), ([INF], 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IP = 0
    if IER_[0] == 3 or IER_[0] == 4 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([3], 0), _KPRINT, ([IP], 0), ([EXACT3], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([3], 0))
    qagi(t4, ([BOUND], 0), ([INF], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 3
    IERV[2] = 1
    IERV[3] = 2
    IP = 0
    if IER_[0] == 4 or IER_[0] == 3 or IER_[0] == 1 or IER_[0] == 2:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([4], 0), _KPRINT, ([IP], 0), ([EXACT4], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([4], 0))
    OFLOW = r1mach(([2], 0))
    qagi(t5, ([BOUND], 0), ([INF], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 5:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([5], 0), _KPRINT, ([IP], 0), ([OFLOW], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    qagi(t1, ([BOUND], 0), ([INF], 0), ([EPSABS], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6 and RESULT_[0] == 0.0 and ABSERR_[0] == 0.0 and NEVAL_[0] == 0 and LAST_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CQAGI FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CQAGI PASSED'/)", [])
    return
