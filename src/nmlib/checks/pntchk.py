from .._rt import _io, sqrt
from ..routines.numxer import numxer
from ..routines.polcof import polcof
from ..routines.polint import polint
from ..routines.polyvl import polyvl
from ..routines.r1mach import r1mach
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

DCHK = [1.0, 0.0, -4.0, 0.0, 24.0, 0.0]
X = [1.0, 2.0, 3.0, -1.0, -2.0, -3.0]
XCHK = [1.0, 0.0, -2.0, 0.0, 1.0, 0.0]
Y = [0.0, 9.0, 64.0, 0.0, 9.0, 64.0]

def pntchk(_LUN, _KPRINT, _IPASS):
    """Quick check for POLINT, POLCOF and POLYVL"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    YF_ = [0.0]
    IERR_ = [0]
    KONTRL_ = [0]
    NERR_ = [0]
    TOL = 0.0
    I = N = 0
    FATAL = False
    C = [0.0]*306
    D = [0.0]*306
    W = [0.0]*312
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' Test POLINT, POLCOF and POLYVL'", [])
    TOL = sqrt(r1mach(([4], 0)))
    IPASS_[oIPASS] = 1
    N = 6
    polint(([N], 0), (X, 0), (Y, 0), (C, 0))
    polcof(([0.0], 0), ([N], 0), (X, 0), (C, 0), (D, 0), (W, 0))
    FATAL = False
    for I in range(1, N + 1):
        if abs(D[I-1] - XCHK[I-1]) > TOL:
            IPASS_[oIPASS] = 0
            FATAL = True
    if FATAL:
        if KPRINT >= 2:
            _io.write(LUN, "/ 'POLCOF ', A, ' test' /                                         ' Taylor coefficients for the quintic should be' /                6X, '1.000', 5X, '0.000', 4X, '-2.000', 5X, '0.000', 5X,          '1.000', 5X, '0.000' /                                            ' Taylor coefficients from POLCOF are' / 1X, 6F10.3 /", ['FAILED', *[_x for I_i in range(1, N + 1) for _x in [D[I_i-1]]]])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ 'POLCOF ', A, ' test' /                                         ' Taylor coefficients for the quintic should be' /                6X, '1.000', 5X, '0.000', 4X, '-2.000', 5X, '0.000', 5X,          '1.000', 5X, '0.000' /                                            ' Taylor coefficients from POLCOF are' / 1X, 6F10.3 /", ['PASSED', *[_x for I_i in range(1, N + 1) for _x in [D[I_i-1]]]])
    polyvl(([5], 0), ([0.0], 0), (YF_, 0), (D, 0), ([N], 0), (X, 0), (C, 0), (W, 0), (IERR_, 0))
    if abs(DCHK[0] - YF_[0]) <= TOL:
        if KPRINT >= 3:
            _io.write(LUN, "' Derivative test ', A /                                          ' The derivatives of the polynomial at zero as ',                 'computed by POLYVL are' / 1X, 6F10.3 /", ['PASSED', YF_[0], *[_x for I_i in range(1, 5 + 1) for _x in [D[I_i-1]]]])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "' Derivative test ', A /                                          ' The derivatives of the polynomial at zero as ',                 'computed by POLYVL are' / 1X, 6F10.3 /", ['FAILED', YF_[0], *[_x for I_i in range(1, 5 + 1) for _x in [D[I_i-1]]]])
    FATAL = False
    for I in range(1, 6):
        if abs(DCHK[I] - D[I-1]) > TOL:
            IPASS_[oIPASS] = 0
            FATAL = True
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "/' 2 Error messages expected'", [])
    polint(([0], 0), (X, 0), (Y, 0), (C, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    X[0] = -1.0
    polint(([N], 0), (X, 0), (Y, 0), (C, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    xsetf((KONTRL_, 0))
    if FATAL:
        if KPRINT >= 2:
            _io.write(LUN, "/ ' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****************POLINT PASSED ALL TESTS**************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ***************POLINT FAILED SOME TESTS**************'", [])
    return
