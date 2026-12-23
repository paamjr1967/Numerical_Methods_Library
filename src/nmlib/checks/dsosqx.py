from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from ..routines.dnrm2 import dnrm2
from ..routines.dsos import dsos
from .dsosfn import dsosfn
from .pass_ import pass_

def dsosqx(_LUN, _KPRINT, _IPASS):
    """Quick check for DSOS."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IFLAG_ = [0]
    AER = FNORM = FNORMS = RER = TOLF = 0.0
    ICNT = IFLAGS = LIW = LWA = N = 0
    FVEC = [0.0]*302
    WA = [0.0]*317
    X = [0.0]*302
    ITEST = [0]*302
    IW = [0]*306
    IFLAGS = 3
    FNORMS = 0.0
    N = 2
    LWA = 17
    LIW = 6
    TOLF = sqrt(d1mach(([4], 0)))
    RER = sqrt(d1mach(([4], 0)))
    AER = 0.0
    if KPRINT >= 2:
        _io.write(LUN, "'1' / '  DSOS QUICK CHECK' /", [])
    IFLAG_[0] = 0
    X[0] = -1.2
    X[1] = 1.0
    dsos(dsosfn, ([N], 0), (X, 0), ([RER], 0), ([AER], 0), ([TOLF], 0), (IFLAG_, 0), (WA, 0), ([LWA], 0), (IW, 0), ([LIW], 0))
    ICNT = 1
    FVEC[0] = dsosfn((X, 0), ([1], 0))
    FVEC[1] = dsosfn((X, 0), ([2], 0))
    FNORM = dnrm2(([N], 0), (FVEC, 0), ([1], 0))
    ITEST[ICNT-1] = 0
    if IFLAG_[0] <= IFLAGS and FNORM - FNORMS <= RER:
        ITEST[ICNT-1] = 1
    if KPRINT != 0:
        if KPRINT >= 3 or KPRINT >= 2 and ITEST[ICNT-1] != 1:
            _io.write(LUN, "' EXPECTED VALUE OF IFLAG AND RESIDUAL NORM', I5, D20.5 /         ' RETURNED VALUE OF IFLAG AND RESIDUAL NORM', I5, D20.5 /", [IFLAGS, FNORMS, IFLAG_[0], FNORM])
        if KPRINT >= 2 or KPRINT == 1 and ITEST[ICNT-1] != 1:
            pass_(_LUN, ([ICNT], 0), (ITEST, ICNT-1))
    LWA = 15
    IFLAG_[0] = 0
    X[0] = -1.2
    X[1] = 1.0
    dsos(dsosfn, ([N], 0), (X, 0), ([RER], 0), ([AER], 0), ([TOLF], 0), (IFLAG_, 0), (WA, 0), ([LWA], 0), (IW, 0), ([LIW], 0))
    ICNT = 2
    ITEST[ICNT-1] = 0
    if IFLAG_[0] == 9:
        ITEST[ICNT-1] = 1
    if KPRINT >= 2 or KPRINT == 1 and ITEST[ICNT-1] != 1:
        pass_(_LUN, ([ICNT], 0), (ITEST, ICNT-1))
    IPASS_[oIPASS] = ITEST[0]*ITEST[1]
    if KPRINT >= 1 and IPASS_[oIPASS] != 1:
        _io.write(LUN, "/' **********WARNING -- DSOS FAILED SOME TESTS**********'", [])
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, "/' ----------DSOS PASSED ALL TESTS----------'", [])
    return
