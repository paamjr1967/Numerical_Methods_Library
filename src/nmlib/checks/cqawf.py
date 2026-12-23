from .._rt import _io, sqrt
from .cprin import cprin
from .f0f import f0f
from .f1f import f1f
from ..routines.qawf import qawf
from ..routines.r1mach import r1mach

EXACT0 = 1.422552162575912
PI = 3.141592653589793

def cqawf(_LUN, _KPRINT, _IPASS):
    """Quick check for QAWF."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ABSERR_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    LST_ = [0]
    NEVAL_ = [0]
    INTEGR_ = [0]
    A = EPSABS = EPMACH = ERROR = OMEGA = UFLOW = 0.0
    IP = LENW = LIMIT = LIMLST = MAXP1 = LENIW = 0
    WORK = [0.0]*1725
    IERV = [0]*303
    IWORK = [0]*750
    if KPRINT >= 2:
        _io.write(LUN, "('1QAWF QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    MAXP1 = 21
    LIMLST = 50
    LIMIT = 200
    LENIW = LIMIT*2 + LIMLST
    LENW = LENIW*2 + MAXP1*25
    EPMACH = r1mach(([4], 0))
    EPSABS = max(sqrt(EPMACH), 0.001)
    A = 0.0
    OMEGA = 8.0
    INTEGR_[0] = 2
    qawf(f0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    ERROR = abs(EXACT0 - RESULT_[0])
    if IER_[0] == 0 and ERROR <= ABSERR_[0] and ABSERR_[0] <= EPSABS:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LIMLST = 3
    LENIW = 403
    LENW = LENIW*2 + MAXP1*25
    qawf(f0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LIMLST = 50
    LENIW = LIMIT*2 + LIMLST
    LENW = LENIW*2 + MAXP1*25
    UFLOW = r1mach(([1], 0))
    qawf(f1f, ([A], 0), ([0.0], 0), ([1], 0), ([UFLOW], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IP = 0
    if IER_[0] == 3 or IER_[0] == 4 or IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([3], 0), _KPRINT, ([IP], 0), ([PI], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([3], 0))
    LIMLST = 50
    LENIW = 20
    qawf(f0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LIMLST = 50
    LENIW = 52
    LENW = LENIW*2 + MAXP1*25
    qawf(f0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 7:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    cprin(_LUN, ([7], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CQAWF FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CQAWF PASSED'/)", [])
    return
