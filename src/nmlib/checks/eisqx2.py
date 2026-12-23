from .._rt import _io, _rview, sqrt
from ..routines.chiev import chiev
from ..routines.r1mach import r1mach
from ..routines.ssiev import ssiev
from ..routines.sspev import sspev

LDA = 4
N = 4
LDV = 4
AP = [5.0, 4.0, 5.0, 1.0, 1.0, 4.0, 1.0, 1.0, 2.0, 4.0]
EK = [1.0, 2.0, 5.0, 10.0]

def eisqx2(_LUN, _KPRINT, _IPASS):
    """Quick check for SSIEV, CHIEV and SSPEV."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    INFO_ = [0]
    JOB = I = J = ID = 0
    ERR = ERRI = RELERR = 0.0
    EQ1 = [0.0]*16
    A1 = [0.0]*316
    A2 = [0.0]*310
    E = [0.0]*304
    W = [0.0]*316
    AC = [complex(0.0, 0.0)]*316
    IPASS_[oIPASS] = 1
    RELERR = sqrt(r1mach(([4], 0)))
    ID = 0
    for J in range(1, N + 1):
        for I in range(1, J + 1):
            ID = ID + 1
            A1[I+J*4-5] = AP[ID-1]
            A2[ID-1] = AP[ID-1]
            AC[I+J*4-5] = complex(AP[ID-1], 0.0)
    JOB = 1
    chiev(_rview(AC, 0), ([LDA], 0), ([N], 0), (E, 0), _rview(EQ1, 0), ([LDV], 0), (W, 0), ([JOB], 0), (INFO_, 0))
    if INFO_[0] != 0:
        if KPRINT >= 2:
            _io.write(LUN, "1X, 'Eigenvalue iteration failed to converge in ', A5,            ', INFO = ', I4", ['CHIEV', INFO_[0]])
        IPASS_[oIPASS] = 0
    for J in range(1, N + 1):
        ERR = abs(E[J-1] - EK[0])
        ID = 1
        for I in range(2, N + 1):
            ERRI = abs(E[J-1] - EK[I-1])
            if ERRI < ERR:
                ID = I
            ERR = min(ERRI, ERR)
        if abs(E[J-1] - EK[ID-1])/abs(EK[ID-1]) >= RELERR:
            IPASS_[oIPASS] = 0
    ssiev((A1, 0), ([LDA], 0), ([N], 0), (E, 0), (W, 0), ([JOB], 0), (INFO_, 0))
    if INFO_[0] != 0:
        if KPRINT >= 2:
            _io.write(LUN, "1X, 'Eigenvalue iteration failed to converge in ', A5,            ', INFO = ', I4", ['SSIEV', INFO_[0]])
        IPASS_[oIPASS] = 0
    for J in range(1, N + 1):
        ERR = abs(E[J-1] - EK[0])
        ID = 1
        for I in range(2, N + 1):
            ERRI = abs(E[J-1] - EK[I-1])
            if ERRI < ERR:
                ID = I
            ERR = min(ERRI, ERR)
        if abs(E[J-1] - EK[ID-1])/abs(EK[ID-1]) >= RELERR:
            IPASS_[oIPASS] = 0
    JOB = 0
    sspev((A2, 0), ([N], 0), (E, 0), (EQ1, 0), ([LDV], 0), (W, 0), ([JOB], 0), (INFO_, 0))
    if INFO_[0] != 0:
        if KPRINT >= 2:
            _io.write(LUN, "1X, 'Eigenvalue iteration failed to converge in ', A5,            ', INFO = ', I4", ['SSPEV', INFO_[0]])
        IPASS_[oIPASS] = 0
    for J in range(1, N + 1):
        ERR = abs(E[J-1] - EK[0])
        ID = 1
        for I in range(2, N + 1):
            ERRI = abs(E[J-1] - EK[I-1])
            if ERRI < ERR:
                ID = I
            ERR = min(ERRI, ERR)
        if abs(E[J-1] - EK[ID-1])/abs(EK[ID-1]) >= RELERR:
            IPASS_[oIPASS] = 0
    if KPRINT >= 2 and IPASS_[oIPASS] != 0:
        _io.write(LUN, '25H EISQX2 PASSES ALL TESTS.', [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, '25H EISQX2 FAILS SOME TESTS.', [])
    return
