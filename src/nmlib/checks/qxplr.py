from .._rt import _io, cos
from ..routines.hwsplr import hwsplr
from ..routines.pimach import pimach

def qxplr(_LUN, _KPRINT, _IPASS):
    """"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    PERTRB_ = [0.0]
    IERROR_ = [0]
    IDIMF = M = MBDCND = N = NBDCND = MP1 = NP1 = I = J = 0
    ERMAX = A = B = C = PI = DUM = D = ELMBDA = BDA = BDB = ERR = Z = 0.0
    F = [0.0]*5300
    BDC = [0.0]*351
    BDD = [0.0]*351
    W = [0.0]*1500
    R = [0.0]*351
    THETA = [0.0]*349
    IDIMF = 100
    ERMAX = 0.001
    A = 0.0
    B = 1.0
    M = 50
    MBDCND = 5
    C = 0.0
    PI = pimach(([DUM], 0))
    D = PI/2.0
    N = 48
    NBDCND = 3
    ELMBDA = 0.0
    MP1 = M + 1
    NP1 = N + 1
    for I in range(1, MP1 + 1):
        R[I-1] = (I - 1)/50.0
    for J in range(1, NP1 + 1):
        THETA[J-1] = (J - 1)*PI/96.0
    for I in range(1, MP1 + 1):
        BDC[I-1] = 0.0
        BDD[I-1] = 0.0
    for J in range(1, NP1 + 1):
        F[MP1+J*100-101] = 1.0 - cos(4.0*THETA[J-1])
    for I in range(1, M + 1):
        for J in range(1, NP1 + 1):
            F[I+J*100-101] = 16.0*R[I-1]**2
    hwsplr(([A], 0), ([B], 0), ([M], 0), ([MBDCND], 0), ([BDA], 0), ([BDB], 0), ([C], 0), ([D], 0), ([N], 0), ([NBDCND], 0), (BDC, 0), (BDD, 0), ([ELMBDA], 0), (F, 0), ([IDIMF], 0), (PERTRB_, 0), (IERROR_, 0), (W, 0))
    ERR = 0.0
    for I in range(1, MP1 + 1):
        for J in range(1, NP1 + 1):
            Z = abs(F[I+J*100-101] - R[I-1]**4*(1.0 - cos(4.0*THETA[J-1])))
            if Z > ERR:
                ERR = Z
    IPASS_[oIPASS] = 1
    if ERR > ERMAX:
        IPASS_[oIPASS] = 0
    if KPRINT == 0:
        return
    if KPRINT >= 2 or IPASS_[oIPASS] == 0:
        _io.write(LUN, "'1',20X,'SUBROUTINE HWSPLR EXAMPLE'///                            10X,'THE OUTPUT FROM THE NCAR CONTROL DATA 7600 WAS'//            32X,'IERROR = 0'/                                                 18X,'DISCRETIZATION ERROR = 6.19134E-04'/                         12X,'REQUIRED LENGTH OF W ARRAY = 882'//                          10X,'THE OUTPUT FROM YOUR COMPUTER IS'//                          32X,'IERROR =',I2/                                                18X,'DISCRETIZATION ERROR =',1PE12.5/                             12X,'REQUIRED LENGTH OF W ARRAY =',I4", [IERROR_[0], ERR, int(W[0])])
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "60X,'PASS'/", [])
        else:
            _io.write(LUN, "60X,'FAIL'/", [])
    return
