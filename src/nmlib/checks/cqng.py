from .._rt import _io, sqrt
from .cprin import cprin
from .f1n import f1n
from .f2n import f2n
from ..routines.qng import qng
from ..routines.r1mach import r1mach

EXACT1 = 0.7281029132255818
EXACT2 = 10.0

def cqng(_LUN, _KPRINT, _IPASS):
    """Quick check for QNG."""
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
        _io.write(LUN, "('1QNG QUICK CHECK'/)", [])
    IPASS_[oIPASS] = 1
    EPSABS = 0.0
    EPMACH = r1mach(([4], 0))
    UFLOW = r1mach(([1], 0))
    EPSREL = max(sqrt(EPMACH), 1e-08)
    A = 0.0
    B = 1.0
    qng(f1n, ([A], 0), ([B], 0), ([EPSABS], 0), ([EPSREL], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0))
    IERV[0] = IER_[0]
    IP = 0
    ERROR = abs(EXACT1 - RESULT_[0])
    if IER_[0] == 0 and ERROR <= ABSERR_[0] and ABSERR_[0] <= EPSREL*abs(EXACT1):
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    if KPRINT != 0:
        cprin(_LUN, ([0], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    qng(f2n, ([A], 0), ([B], 0), ([UFLOW], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 1:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    if KPRINT != 0:
        cprin(_LUN, ([1], 0), _KPRINT, ([IP], 0), ([EXACT2], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    EPSABS = 0.0
    EPSREL = 0.0
    qng(f1n, ([A], 0), ([B], 0), ([EPSABS], 0), ([0.0], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IER_, 0))
    IERV[0] = IER_[0]
    IP = 0
    if IER_[0] == 6 and RESULT_[0] == 0.0 and ABSERR_[0] == 0.0 and NEVAL_[0] == 0:
        IP = 1
    if IP == 0:
        IPASS_[oIPASS] = 0
    if KPRINT != 0:
        cprin(_LUN, ([6], 0), _KPRINT, ([IP], 0), ([EXACT1], 0), (RESULT_, 0), (ABSERR_, 0), (NEVAL_, 0), (IERV, 0), ([1], 0))
    if KPRINT >= 1:
        if IPASS_[oIPASS] == 0:
            _io.write(LUN, "(/' SOME TEST(S) IN CQNG FAILED'/)", [])
        elif KPRINT >= 2:
            _io.write(LUN, "(/' ALL TEST(S) IN CQNG PASSED'/)", [])
    return
