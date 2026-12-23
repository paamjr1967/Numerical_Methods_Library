from .._rt import _io, _rview, sqrt
from ..routines.cpzero import cpzero
from ..routines.r1mach import r1mach
from ..routines.rpzero import rpzero

IDEG = 5
A = [1.0, -3.7, 7.4, -10.8, 10.8, -6.8]
ZK = [complex(1.7, 0.0), complex(1.0, 1.0), complex(1.0, -1.0), complex(0.0, 1.4142135623730951), 
    complex(0.0, -1.4142135623730951)]

def cprpqx(_LUN, _KPRINT, _IPASS):
    """Quick check for CPZERO and RPZERO."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    INFO_ = [0]
    IDEGP1 = I = J = ID = 0
    ERR = ERRI = RELERR = 0.0
    AC = [complex(0.0, 0.0)]*306
    Z = [complex(0.0, 0.0)]*305
    W = [complex(0.0, 0.0)]*321
    IPASS_[oIPASS] = 1
    IDEGP1 = IDEG + 1
    RELERR = sqrt(r1mach(([4], 0)))
    for J in range(1, IDEGP1 + 1):
        AC[J-1] = complex(A[J-1], 0.0)
    INFO_[0] = 0
    cpzero(([IDEG], 0), (AC, 0), (Z, 0), (W, 3), (INFO_, 0), _rview(W, 0))
    if INFO_[0] != 0:
        IPASS_[oIPASS] = 0
        if INFO_[0] == 1 and KPRINT >= 1:
            _io.write(LUN, "' CPZERO TEST FAILS: LEADING COEFFICIENT OR DEGREE OF',     ' POLYNOMIAL IS ZERO'", [])
        if INFO_[0] == 2 and KPRINT >= 1:
            _io.write(LUN, "' CPZERO TEST FAILS: NON-CONVERGENCE IN 125 ITERATIONS'", [])
    for J in range(1, IDEG + 1):
        ERR = abs(Z[J-1] - ZK[0])
        ID = 1
        for I in range(2, IDEG + 1):
            ERRI = abs(Z[J-1] - ZK[I-1])
            if ERRI < ERR:
                ID = I
            ERR = min(ERRI, ERR)
        if abs(Z[J-1] - ZK[ID-1])/abs(ZK[ID-1]) >= RELERR:
            IPASS_[oIPASS] = 0
    INFO_[0] = 0
    rpzero(([IDEG], 0), (A, 0), (Z, 0), (W, 3), (INFO_, 0), _rview(W, 0))
    if INFO_[0] != 0:
        IPASS_[oIPASS] = 0
        if INFO_[0] == 1 and KPRINT >= 1:
            _io.write(LUN, "' RPZERO TEST FAILS: LEADING COEFFICIENT OR DEGREE OF',     ' POLYNOMIAL IS ZERO'", [])
        if INFO_[0] == 2 and KPRINT >= 1:
            _io.write(LUN, "' RPZERO TEST FAILS: NON-CONVERGENCE IN 125 ITERATIONS'", [])
    for J in range(1, IDEG + 1):
        ERR = abs(Z[J-1] - ZK[0])
        ID = 1
        for I in range(2, IDEG + 1):
            ERRI = abs(Z[J-1] - ZK[I-1])
            if ERRI < ERR:
                ID = I
            ERR = min(ERRI, ERR)
        if abs(Z[J-1] - ZK[ID-1])/abs(ZK[ID-1]) >= RELERR:
            IPASS_[oIPASS] = 0
    if KPRINT >= 2 and IPASS_[oIPASS] != 0:
        _io.write(LUN, '25H CPRPQX PASSES ALL TESTS.', [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, '25H CPRPQX FAILS SOME TESTS.', [])
    return
