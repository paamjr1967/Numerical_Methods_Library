from .._rt import _io, sqrt
from .cprin import cprin
from .f0o import f0o
from .f1o import f1o
from .f2o import f2o
from ..routines.qawo import qawo
from ..routines.r1mach import r1mach

EXACT0 = 10428.72789432789
PI = 3.141592653589793

def cqawo(_LUN, _KPRINT, _IPASS):
    """Quick check for QAWO."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ABSERR_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    INTEGR_ = [0]
    LAST_ = [0]
    NEVAL_ = [0]
    A = B = EPMACH = EPSABS = EPSREL = ERROR = OFLOW = OMEGA = UFLOW = 0.0
    IP = LENW = MAXP1 = LENIW = 0
    WORK = [0.0]*1625
    IERV = [0]*304
    IWORK = [0]*700
    if KPRINT >= 2:
        _io.write(LUN, "('1QAWO QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    MAXP1 = 21
    LENIW = 400
    LENW = LENIW*2 + MAXP1*25
    EPSABS = 0.0
    EPMACH = r1mach(([4], 0))
    EPSREL = max(sqrt(EPMACH), 1e-08)
    A = 0.0
    B = PI
    OMEGA = 1.0
    INTEGR_[0] = 2
    qawo(f0o, ([A], 0), ([B], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    ERROR = abs(EXACT0 - RESULT_[0])
    if IER_[0] == 0 and ERROR <= ABSERR_[0] and ABSERR_[0] <= EPSREL*abs(EXACT0):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LENIW = 2
    LENW = LENIW*2 + MAXP1*25
    qawo(f0o, ([A], 0), ([B], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    UFLOW = r1mach(([1], 0))
    LENIW = 400
    LENW = LENIW*2 + MAXP1*25
    qawo(f0o, ([A], 0), ([B], 0), ([OMEGA], 0), (INTEGR_, 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IP = 0
    if IER_[0] == 2 or IER_[0] == 4 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([2], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([3], 0))
    B = 5.0
    OMEGA = 0.0
    INTEGR_[0] = 1
    qawo(f1o, ([A], 0), ([B], 0), ([OMEGA], 0), (INTEGR_, 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IP = 0
    if IER_[0] == 3 or IER_[0] == 4 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([3], 0), _KPRINT, ([IP], 0), ([PI], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([3], 0))
    B = 1.0
    OFLOW = r1mach(([2], 0))
    qawo(f2o, ([A], 0), ([B], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 5:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([5], 0), _KPRINT, ([IP], 0), ([OFLOW], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    INTEGR_[0] = 3
    qawo(f0o, ([A], 0), ([B], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (LAST_, 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6 and RESULT_[0] == 0.0 and ABSERR_[0] == 0.0 and NEVAL_[0] == 0 and LAST_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CQAWO FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CQAWO PASSED'/)", [])
    return
