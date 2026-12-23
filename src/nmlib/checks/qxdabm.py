from .._rt import _io, _pow, atan, sqrt
from ..routines.d1mach import d1mach
from ..routines.ddeabm import ddeabm
from .dfdeqc import dfdeqc

def qxdabm(_LUN, _KPRINT, _IPASS):
    """Test the DEPAC routine DDEABM."""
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
    N = LIW = LRW = NSTEP = 0
    R = RELTOL = 0.0
    INFO = [0]*315
    IWORK = [0]*351
    RWORK = [0.0]*514
    U = [0.0]*304
    if KPRINT >= 2:
        _io.write(LUN, "'1'/' ------------  DDEABM QUICK CHECK OUTPUT',                   ' ------------'", [])
    N = 4
    LRW = 214
    LIW = 51
    T_[0] = 0.0
    TOUT_[0] = 8.0*atan(1.0)
    U[0] = 1.0
    U[1] = 0.0
    U[2] = 0.0
    U[3] = 1.0
    IPASS_[oIPASS] = 1
    NSTEP = 0
    RELTOL = sqrt(d1mach(([4], 0)))
    RELERR_[0] = 0.1*RELTOL
    ABSERR_[0] = _pow(RELERR_[0], 1.5)
    INFO[0] = 0
    INFO[1] = 0
    INFO[2] = 1
    INFO[3] = 0
    if KPRINT > 2:
        _io.write(LUN, "/ ' RELERR = ', D16.8, '   ABSERR =', D16.8 /                     12X, 'T', 19X, 'R' / 2D20.8", [RELERR_[0], ABSERR_[0], T_[0], 1.0])
    while True:
        ddeabm(dfdeqc, ([N], 0), (T_, 0), (U, 0), (TOUT_, 0), (INFO, 0), (RELERR_, 0), (ABSERR_, 0), (IDID_, 0), (RWORK, 0), ([LRW], 0), (IWORK, 0), ([LIW], 0), (RPAR_, 0), (IPAR_, 0))
        R = sqrt(U[0]*U[0] + U[1]*U[1])
        if abs(R - 1.0) > RELTOL:
            IPASS_[oIPASS] = 0
        if KPRINT > 2:
            _io.write(LUN, '2D20.8', [T_[0], R])
        INFO[0] = 1
        if IDID_[0] == 1:
            continue
        if IDID_[0] == -1:
            NSTEP = NSTEP + 500
            if NSTEP < 2000:
                continue
        break
    if IDID_[0] < 1:
        IPASS_[oIPASS] = 0
    if KPRINT > 1 and IDID_[0] < 1:
        _io.write(LUN, "1X, 'ERROR RETURN FROM DDEABM.  IDID = ', I3", [IDID_[0]])
    if KPRINT > 1 and IPASS_[oIPASS] == 1:
        _io.write(LUN, "/ ' ------------  DDEABM PASSED TESTS  ------------'", [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, "/ ' ************  DDEABM FAILED TESTS  ************'", [])
    return
