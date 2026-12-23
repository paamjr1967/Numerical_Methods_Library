from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from .df0f import df0f
from .df1f import df1f
from .dprin import dprin
from ..routines.dqawf import dqawf

EXACT0 = 1.422552162575912
PI = 3.141592653589793

def cdqawf(_LUN, _KPRINT, _IPASS):
    """Quick check for DQAWF."""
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
    IERV = [0]*304
    IWORK = [0]*750
    if KPRINT >= 2:
        _io.write(LUN, "('1DQAWF QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    MAXP1 = 21
    LIMLST = 50
    LIMIT = 200
    LENIW = LIMIT*2 + LIMLST
    LENW = LENIW*2 + MAXP1*25
    EPMACH = d1mach(([4], 0))
    EPSABS = max(sqrt(EPMACH), 0.001)
    A = 0.0
    OMEGA = 8.0
    INTEGR_[0] = 2
    dqawf(df0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    ERROR = abs(EXACT0 - RESULT_[0])
    if IER_[0] == 0 and ERROR <= ABSERR_[0] and ABSERR_[0] <= EPSABS:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LIMLST = 3
    LENIW = 403
    LENW = LENIW*2 + MAXP1*25
    dqawf(df0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LIMLST = 50
    LENIW = LIMIT*2 + LIMLST
    LENW = LENIW*2 + MAXP1*25
    UFLOW = d1mach(([1], 0))
    dqawf(df1f, ([A], 0), ([0.0], 0), ([1], 0), ([UFLOW], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IERV[1] = 4
    IERV[2] = 1
    IERV[3] = 2
    IP = 0
    if IER_[0] == 3 or IER_[0] == 4 or IER_[0] == 1 or IER_[0] == 2:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([3], 0), _KPRINT, ([IP], 0), ([PI], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([4], 0))
    LIMLST = 50
    LENIW = 20
    dqawf(df0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    LIMLST = 50
    LENIW = 52
    LENW = LENIW*2 + MAXP1*25
    dqawf(df0f, ([A], 0), ([OMEGA], 0), (INTEGR_, 0), ([EPSABS], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0), ([LIMLST], 0), (LST_, 0), ([LENIW], 0), ([MAXP1], 0), ([LENW], 0), (IWORK, 0), (WORK, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 7:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    dprin(_LUN, ([7], 0), _KPRINT, ([IP], 0), ([EXACT0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CDQAWF FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CDQAWF PASSED'/)", [])
    return
