from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from ..routines.denorm import denorm
from ..routines.dnsqe import dnsqe
from .dqfcn2 import dqfcn2
from .dqjac2 import dqjac2
from .pass_ import pass_

def dnsqqk(_LUN, _KPRINT, _IPASS):
    """Quick check for DNSQE and DNSQ."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    INFO_ = [0]
    N_ = [0]
    FNORM = FNORMS = TOL = 0.0
    ICNT = INFOS = IOPT = LWA = NPRINT = 0
    FVEC = [0.0]*302
    WA = [0.0]*319
    X = [0.0]*302
    ITEST = [0]*303
    INFOS = 1
    FNORMS = 0.0
    N_[0] = 2
    LWA = 19
    NPRINT = -1
    TOL = sqrt(d1mach(([4], 0)))
    if KPRINT >= 2:
        _io.write(LUN, "'1' / '  DNSQE QUICK CHECK'/", [])
    IOPT = 1
    X[0] = -1.2
    X[1] = 1.0
    dnsqe(dqfcn2, dqjac2, ([IOPT], 0), (N_, 0), (X, 0), (FVEC, 0), ([TOL], 0), ([NPRINT], 0), (INFO_, 0), (WA, 0), ([LWA], 0))
    ICNT = 1
    FNORM = denorm((N_, 0), (FVEC, 0))
    ITEST[ICNT-1] = 0
    if INFO_[0] == INFOS and FNORM - FNORMS <= TOL:
        ITEST[ICNT-1] = 1
    if KPRINT != 0:
        if KPRINT >= 2 and ITEST[ICNT-1] != 1 or KPRINT >= 3:
            _io.write(LUN, "' EXPECTED VALUE OF INFO AND RESIDUAL NORM', I5, D20.5 /          ' RETURNED VALUE OF INFO AND RESIDUAL NORM', I5, D20.5 /", [INFOS, FNORMS, INFO_[0], FNORM])
        if KPRINT >= 2 or KPRINT == 1 and ITEST[ICNT-1] != 1:
            pass_(_LUN, ([ICNT], 0), (ITEST, ICNT-1))
    IOPT = 2
    X[0] = -1.2
    X[1] = 1.0
    dnsqe(dqfcn2, dqjac2, ([IOPT], 0), (N_, 0), (X, 0), (FVEC, 0), ([TOL], 0), ([NPRINT], 0), (INFO_, 0), (WA, 0), ([LWA], 0))
    ICNT = 2
    FNORM = denorm((N_, 0), (FVEC, 0))
    ITEST[ICNT-1] = 0
    if INFO_[0] == INFOS and FNORM - FNORMS <= TOL:
        ITEST[ICNT-1] = 1
    if KPRINT != 0:
        if KPRINT >= 3 or KPRINT >= 2 and ITEST[ICNT-1] != 1:
            _io.write(LUN, "' EXPECTED VALUE OF INFO AND RESIDUAL NORM', I5, D20.5 /          ' RETURNED VALUE OF INFO AND RESIDUAL NORM', I5, D20.5 /", [INFOS, FNORMS, INFO_[0], FNORM])
        if KPRINT >= 2 or KPRINT == 1 and ITEST[ICNT-1] != 1:
            pass_(_LUN, ([ICNT], 0), (ITEST, ICNT-1))
    LWA = 15
    IOPT = 1
    X[0] = -1.2
    X[1] = 1.0
    dnsqe(dqfcn2, dqjac2, ([IOPT], 0), (N_, 0), (X, 0), (FVEC, 0), ([TOL], 0), ([NPRINT], 0), (INFO_, 0), (WA, 0), ([LWA], 0))
    ICNT = 3
    ITEST[ICNT-1] = 0
    if INFO_[0] == 0:
        ITEST[ICNT-1] = 1
    if KPRINT >= 2 or KPRINT == 1 and ITEST[ICNT-1] != 1:
        pass_(_LUN, ([ICNT], 0), (ITEST, ICNT-1))
    IPASS_[oIPASS] = ITEST[0]*ITEST[1]*ITEST[2]
    if KPRINT >= 1 and IPASS_[oIPASS] != 1:
        _io.write(LUN, "/' **********WARNING -- DNSQE/DNSQ FAILED SOME TESTS****',        '******'", [])
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, "/' ----------DNSQE/DNSQ PASSED ALL TESTS----------'", [])
    return
