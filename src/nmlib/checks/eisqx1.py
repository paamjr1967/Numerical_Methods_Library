from .._rt import _io, _rview, sqrt
from ..routines.cgeev import cgeev
from ..routines.r1mach import r1mach
from ..routines.sgeev import sgeev

LDA = 3
N = 3
LDV = 3
A = [1.0, -2.0, 6.0, -1.0, 0.0, -3.0, 2.0, 5.0, 6.0]
EK = [-1.0, 3.0, 5.0]

def eisqx1(_LUN, _KPRINT, _IPASS):
    """Quick check for SGEEV and CGEEV."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    INFO_ = [0]
    JOB = I = J = ID = 0
    ERR = ERRI = RELERR = RECJ = 0.0
    W = [0.0]*309
    AC = [complex(0.0, 0.0)]*309
    EC = [complex(0.0, 0.0)]*303
    VC = [complex(0.0, 0.0)]*309
    IPASS_[oIPASS] = 1
    RELERR = sqrt(r1mach(([4], 0)))
    for J in range(1, N + 1):
        for I in range(1, N + 1):
            AC[I+J*3-4] = complex(A[I+J*3-4], 0.0)
    JOB = 1
    cgeev(_rview(AC, 0), ([LDA], 0), ([N], 0), _rview(EC, 0), _rview(VC, 0), ([LDV], 0), (W, 0), ([JOB], 0), (INFO_, 0))
    if INFO_[0] != 0:
        if KPRINT >= 2:
            _io.write(LUN, "1X, 'Eigenvalue iteration failed to converge in ', A5,            ', INFO = ', I4", ['CGEEV', INFO_[0]])
        IPASS_[oIPASS] = 0
    for J in range(1, N + 1):
        ERR = abs(EC[J-1].imag)
        if ERR >= RELERR:
            IPASS_[oIPASS] = 0
        RECJ = EC[J-1].real
        ERR = abs(RECJ - EK[0])
        ID = 1
        for I in range(2, N + 1):
            ERRI = abs(RECJ - EK[I-1])
            if ERRI < ERR:
                ID = I
            ERR = min(ERRI, ERR)
        if abs(RECJ - EK[ID-1])/abs(EK[ID-1]) >= RELERR:
            IPASS_[oIPASS] = 0
    JOB = 0
    sgeev((A, 0), ([LDA], 0), ([N], 0), _rview(EC, 0), _rview(VC, 0), ([LDV], 0), (W, 0), ([JOB], 0), (INFO_, 0))
    if INFO_[0] != 0:
        if KPRINT >= 2:
            _io.write(LUN, "1X, 'Eigenvalue iteration failed to converge in ', A5,            ', INFO = ', I4", ['SGEEV', INFO_[0]])
        IPASS_[oIPASS] = 0
    for J in range(1, N + 1):
        ERR = abs(EC[J-1].imag)
        if ERR >= RELERR:
            IPASS_[oIPASS] = 0
        RECJ = EC[J-1].real
        ERR = abs(RECJ - EK[0])
        ID = 1
        for I in range(2, N + 1):
            ERRI = abs(RECJ - EK[I-1])
            if ERRI < ERR:
                ID = I
            ERR = min(ERRI, ERR)
        if abs(RECJ - EK[ID-1])/abs(EK[ID-1]) >= RELERR:
            IPASS_[oIPASS] = 0
    if KPRINT >= 2 and IPASS_[oIPASS] != 0:
        _io.write(LUN, '25H EISQX1 PASSES ALL TESTS.', [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, '25H EISQX1 FAILS SOME TESTS.', [])
    return
