from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from .df1n import df1n
from .df2n import df2n
from .dprin import dprin
from ..routines.dqng import dqng

EXACT1 = 0.7281029132255818
EXACT2 = 10.0

def cdqng(_LUN, _KPRINT, _IPASS):
    """Quick check for DQNG."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ABSERR_ = [0.0]
    RESULT_ = [0.0]
    IER_ = [0]
    NEVAL_ = [0]
    A = B = EPMACH = EPSABS = EPSREL = ERROR = UFLOW = 0.0
    IP = 0
    IERV = [0]*301
    if KPRINT >= 2:
        _io.write(LUN, "('1DQNG QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    EPSABS = 0.0
    EPMACH = d1mach(([4], 0))
    UFLOW = d1mach(([1], 0))
    EPSREL = max(sqrt(EPMACH), 1e-08)
    A = 0.0
    B = 1.0
    dqng(df1n, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0))
    dqng(df1n, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0))
    IERV[0] = IER_[0]
    IP = 0
    ERROR = abs(EXACT1 - RESULT_[0])
    if IER_[0] == 0 and ERROR <= ABSERR_[0] and ABSERR_[0] <= EPSREL*abs(EXACT1):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    if KPRINT != 0:
        dprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    dqng(df2n, ([A], 0), ([B], 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    if KPRINT != 0:
        dprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT2], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    EPSABS = 0.0
    EPSREL = 0.0
    dqng(df1n, ([A], 0), ([B], 0), ([EPSABS], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6 and RESULT_[0] == 0.0 and ABSERR_[0] == 0.0 and NEVAL_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    if KPRINT != 0:
        dprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CDQNG FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CDQNG PASSED'/)", [])
    return
