from .._rt import _io, cos
from ..routines.hwscrt import hwscrt
from ..routines.pimach import pimach

def qxcrt(_LUN, _KPRINT, _IPASS):
    """"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    PERTRB_ = [0.0]
    IERROR_ = [0]
    IDIMF = M = MBDCND = N = NBDCND = MP1 = NP1 = I = J = 0
    ERMAX = A = B = C = D = ELMBDA = PI = DUM = PIBY2 = PISQ = BDA = BDC = 0.0
    BDD = ERR = Z = 0.0
    F = [0.0]*3990
    BDB = [0.0]*381
    W = [0.0]*1500
    X = [0.0]*341
    Y = [0.0]*381
    IDIMF = 45
    ERMAX = 0.001
    A = 0.0
    B = 2.0
    M = 40
    MBDCND = 2
    C = -1.0
    D = 3.0
    N = 80
    NBDCND = 0
    ELMBDA = -4.0
    PI = pimach(([DUM], 0))
    PIBY2 = PI/2.0
    PISQ = PI*PI
    MP1 = M + 1
    NP1 = N + 1
    for I in range(1, MP1 + 1):
        X[I-1] = (I - 1)/20.0
    for J in range(1, NP1 + 1):
        Y[J-1] = -1.0 + (J - 1)/20.0
    for J in range(1, NP1 + 1):
        BDB[J-1] = 4.0*cos((Y[J-1] + 1.0)*PIBY2)
    for J in range(1, NP1 + 1):
        F[J*45-45] = 0.0
    for I in range(2, MP1 + 1):
        for J in range(1, NP1 + 1):
            F[I+J*45-46] = (2.0 - (4.0 + PISQ/4.0)*X[I-1]**2)*cos((Y[J-1] + 1.0)*PIBY2)
    hwscrt(([A], 0), ([B], 0), ([M], 0), ([MBDCND], 0), ([BDA], 0), (BDB, 0), ([C], 0), ([D], 0), ([N], 0), ([NBDCND], 0), ([BDC], 0), ([BDD], 0), ([ELMBDA], 0), (F, 0), ([IDIMF], 0), (PERTRB_, 0), (IERROR_, 0), (W, 0))
    ERR = 0.0
    for I in range(1, MP1 + 1):
        for J in range(1, NP1 + 1):
            Z = abs(F[I+J*45-46] - X[I-1]**2*cos((Y[J-1] + 1.0)*PIBY2))
            if Z > ERR:
                ERR = Z
    IPASS_[oIPASS] = 1
    if ERR > ERMAX:
        IPASS_[oIPASS] = 0
    if KPRINT == 0:
        return
    if KPRINT >= 2 or IPASS_[oIPASS] == 0:
        _io.write(LUN, "'1',20X,'SUBROUTINE HWSCRT EXAMPLE'///                            10X,'THE OUTPUT FROM THE NCAR CONTROL DATA 7600 WAS'//            32X,'IERROR = 0'/                                                 18X,'DISCRETIZATION ERROR = 5.36508E-04'/                         12X,'REQUIRED LENGTH OF W ARRAY = 880'//                          10X,'THE OUTPUT FROM YOUR COMPUTER IS'//                          32X,'IERROR =',I2/                                                18X,'DISCRETIZATION ERROR =',1PE12.5/                             12X,'REQUIRED LENGTH OF W ARRAY =',I4", [IERROR_[0], ERR, int(W[0])])
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "60X,'PASS'/", [])
        else:
            _io.write(LUN, "60X,'FAIL'/", [])
    return
