from .._rt import _io, _pow, atan, sqrt
from ..routines.debdf import debdf
from .fdeqc import fdeqc
from .jac import jac
from ..routines.r1mach import r1mach

def qxbdf(_LUN, _KPRINT, _IPASS):
    """Test the DEPAC routine DEBDF."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IDID_ = [0]
    IPAR_ = [0]
    ABSERR_ = [0.0]
    RELERR_ = [0.0]
    RPAR_ = [0.0]
    T_ = [0.0]
    TOUT_ = [0.0]
    N = LIW = LRW = 0
    R = RELTOL = 0.0
    INFO = [0]*315
    IWORK = [0]*360
    RWORK = [0.0]*606
    U = [0.0]*304
    if KPRINT >= 2:
        _io.write(LUN, "'1'/' ------------  DEBDF QUICK CHECK OUTPUT',                    ' ------------'", [])
    N = 4
    LRW = 306
    LIW = 60
    T_[0] = 0.0
    TOUT_[0] = 8.0*atan(1.0)
    U[0] = 1.0
    U[1] = 0.0
    U[2] = 0.0
    U[3] = 1.0
    IPASS_[oIPASS] = 1
    RELTOL = sqrt(r1mach(([4], 0)))
    RELERR_[0] = 0.001*RELTOL
    ABSERR_[0] = _pow(RELERR_[0], 1.5)
    INFO[0] = 0
    INFO[1] = 0
    INFO[2] = 1
    INFO[3] = 0
    INFO[4] = 1
    INFO[5] = 0
    if KPRINT > 2:
        _io.write(LUN, "/ ' RELERR = ', E16.8, '   ABSERR =', E16.8 /                     12X, 'T', 19X, 'R' / 2E20.8", [RELERR_[0], ABSERR_[0], T_[0], 1.0])
    while True:
        debdf(fdeqc, ([N], 0), (T_, 0), (U, 0), (TOUT_, 0), (INFO, 0), (RELERR_, 0), (ABSERR_, 0), (IDID_, 0), (RWORK, 0), ([LRW], 0), (IWORK, 0), ([LIW], 0), (RPAR_, 0), (IPAR_, 0), jac)
        R = sqrt(U[0]*U[0] + U[1]*U[1])
        if abs(R - 1.0) > RELTOL:
            IPASS_[oIPASS] = 0
        if KPRINT > 2:
            _io.write(LUN, '2E20.8', [T_[0], R])
        INFO[0] = 1
        if IDID_[0] == 1:
            continue
        break
    if IDID_[0] < 1:
        IPASS_[oIPASS] = 0
    if KPRINT > 1 and IDID_[0] < 1:
        _io.write(LUN, "1X, 'ERROR RETURN FROM DEBDF.  IDID = ', I3", [IDID_[0]])
    if KPRINT > 1 and IPASS_[oIPASS] == 1:
        _io.write(LUN, "/ ' ------------  DEBDF PASSED TESTS  ------------'", [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, "/ ' ************  DEBDF FAILED TESTS  ************'", [])
    return
