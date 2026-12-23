from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from .df0s import df0s
from .df1s import df1s
from .df2s import df2s
from .df3s import df3s
from .df4s import df4s
from .df5s import df5s
from .dprin import dprin
from ..routines.dqags import dqags

EXACT0 = 2.0
EXACT1 = 1.15470066904
EXACT2 = 0.00909864525656
EXACT3 = 3.141592653589793
EXACT4 = 1998.4914554328673

def cdqags(_LUN, _KPRINT, _IPASS):
    """Quick check for DQAGS."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ABSERR_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    LAST_ = [0]
    NEVAL_ = [0]
    A = B = EPMACH = EPSABS = EPSREL = ERROR = OFLOW = UFLOW = 0.0
    IP = LENW = LIMIT = 0
    WORK = [0.0]*1100
    IWORK = [0]*500
    IERV = [0]*305
    if KPRINT >= 2:
        _io.write(LUN, "('1DQAGS QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    LIMIT = 200
    LENW = LIMIT*4
    EPSABS = 0.0
    EPMACH = d1mach(([4], 0))
    EPSREL = max(sqrt(EPMACH), 1e-08)
    A = 0.0
    B = 1.0
    dqags(df0s, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    ERROR = abs(RESULT_[0] - EXACT0)
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 0 and ERROR <= EPSREL*abs(EXACT0):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    dqags(df1s, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([1], 0), ([4], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    UFLOW = d1mach(([1], 0))
    A = 0.1
    dqags(df2s, ([A], 0), ([B], 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IP = 0
    if IER_[0] == 2 or IER_[0] == 4 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([2], 0), _KPRINT, ([IP], 0), ([EXACT2], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([3], 0))
    A = 0.0
    B = 5.0
    dqags(df3s, ([A], 0), ([B], 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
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
    dqags(df4s, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 5
    IERV[2] = 3
    IERV[3] = 1
    IERV[4] = 0
    IP = 0
    if IER_[0] == 5 or IER_[0] == 4 or IER_[0] == 3 or IER_[0] == 1 or IER_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([4], 0), _KPRINT, ([IP], 0), ([EXACT4], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([5], 0))
    OFLOW = d1mach(([2], 0))
    dqags(df5s, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 5:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([5], 0), _KPRINT, ([IP], 0), ([OFLOW], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    dqags(df1s, ([A], 0), ([B], 0), ([EPSABS], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6 and RESULT_[0] == 0.0 and ABSERR_[0] == 0.0 and NEVAL_[0] == 0 and LAST_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CDQAGS FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CDQAGS PASSED'/)", [])
    return
