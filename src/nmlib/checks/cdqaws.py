from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from .df0ws import df0ws
from .df1ws import df1ws
from .dprin import dprin
from ..routines.dqaws import dqaws

EXACT0 = 0.5350190569223644
EXACT1 = 1998.491554328673

def cdqaws(_LUN, _KPRINT, _IPASS):
    """Quick check for DQAWS."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    A_ = [0.0]
    ABSERR_ = [0.0]
    B_ = [0.0]
    ALFA_ = [0.0]
    BETA_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    LAST_ = [0]
    NEVAL_ = [0]
    INTEGR_ = [0]
    EPMACH = EPSABS = EPSREL = ERROR = UFLOW = 0.0
    IP = LENW = LIMIT = 0
    WORK = [0.0]*1100
    IWORK = [0]*500
    IERV = [0]*302
    if KPRINT >= 2:
        _io.write(LUN, "('1DQAWS QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    ALFA_[0] = -0.5
    BETA_[0] = -0.5
    INTEGR_[0] = 1
    A_[0] = 0.0
    B_[0] = 1.0
    LIMIT = 200
    LENW = LIMIT*4
    EPSABS = 0.0
    EPMACH = d1mach(([4], 0))
    EPSREL = max(sqrt(EPMACH), 1e-08)
    dqaws(df0ws, (A_, 0), (B_, 0), (ALFA_, 0), (BETA_, 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    ERROR = abs(EXACT0 - RESULT_[0])
    if IER_[0] == 0 and ERROR <= EPSREL*abs(EXACT0):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    dqaws(df0ws, (A_, 0), (B_, 0), (ALFA_, 0), (BETA_, 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([2], 0), ([8], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    UFLOW = d1mach(([1], 0))
    dqaws(df0ws, (A_, 0), (B_, 0), (ALFA_, 0), (BETA_, 0), (INTEGR_, 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 1
    IP = 0
    if IER_[0] == 2 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([2], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([2], 0))
    dqaws(df1ws, (A_, 0), (B_, 0), (ALFA_, 0), (BETA_, 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 1
    IP = 0
    if IER_[0] == 3 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([3], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([2], 0))
    INTEGR_[0] = 0
    dqaws(df1ws, (A_, 0), (B_, 0), (ALFA_, 0), (BETA_, 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMIT], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CDQAWS FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CDQAWS PASSED'/)", [])
    return
