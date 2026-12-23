from .._rt import _io, cos, sin
from ..routines.hwscsp import hwscsp
from ..routines.pimach import pimach

def qxcsp(_LUN, _KPRINT, _IPASS):
    """"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    PERTRB_ = [0.0]
    IERROR_ = [0]
    ERMAX = PI = DUM = TS = TF = RS = RF = ELMBDA = DTHETA = DR = CI4 = BDTS = 0.0
    BDRS = BDRF = ERR = Z = DPHI = SI = 0.0
    INTL = M = MBDCND = N = NBDCND = IDIMF = MP1 = I = NP1 = J = 0
    F = [0.0]*1884
    BDTF = [0.0]*333
    W = [0.0]*1500
    R = [0.0]*333
    THETA = [0.0]*348
    ERMAX = 0.001
    PI = pimach(([DUM], 0))
    INTL = 0
    TS = 0.0
    TF = PI/2.0
    M = 36
    MBDCND = 6
    RS = 0.0
    RF = 1.0
    N = 32
    NBDCND = 5
    ELMBDA = 0.0
    IDIMF = 48
    MP1 = M + 1
    DTHETA = TF/M
    for I in range(1, MP1 + 1):
        THETA[I-1] = (I - 1)*DTHETA
    NP1 = N + 1
    DR = 1.0/N
    for J in range(1, NP1 + 1):
        R[J-1] = (J - 1)*DR
    for J in range(1, NP1 + 1):
        BDTF[J-1] = 0.0
    for I in range(1, MP1 + 1):
        F[I+N*48-1] = cos(THETA[I-1])**4
    for I in range(1, MP1 + 1):
        CI4 = 12.0*cos(THETA[I-1])**2
        for J in range(1, N + 1):
            F[I+J*48-49] = CI4*R[J-1]**2
    hwscsp(([INTL], 0), ([TS], 0), ([TF], 0), ([M], 0), ([MBDCND], 0), ([BDTS], 0), (BDTF, 0), ([RS], 0), ([RF], 0), ([N], 0), ([NBDCND], 0), ([BDRS], 0), ([BDRF], 0), ([ELMBDA], 0), (F, 0), ([IDIMF], 0), (PERTRB_, 0), (IERROR_, 0), (W, 0))
    ERR = 0.0
    for I in range(1, MP1 + 1):
        CI4 = cos(THETA[I-1])**4
        for J in range(1, N + 1):
            Z = abs(F[I+J*48-49] - CI4*R[J-1]**4)
            if Z > ERR:
                ERR = Z
    IPASS_[oIPASS] = 1
    if ERR > ERMAX:
        IPASS_[oIPASS] = 0
    if KPRINT != 0:
        if KPRINT >= 2 or IPASS_[oIPASS] == 0:
            _io.write(LUN, "'1',20X,'SUBROUTINE HWSCSP EXAMPLE 1'///                          10X,'THE OUTPUT FROM THE NCAR CONTROL DATA 7600 WAS'//            32X,'IERROR = 0'/                                                 18X,'DISCRETIZATION ERROR = 7.99842E-04'/                         12X,'REQUIRED LENGTH OF W ARRAY = 775'//                          10X,'THE OUTPUT FROM YOUR COMPUTER IS'//                          32X,'IERROR =',I2/                                                18X,'DISCRETIZATION ERROR =',1PE12.5/                             12X,'REQUIRED LENGTH OF W ARRAY =',I4", [IERROR_[0], ERR, int(W[0])])
            if IPASS_[oIPASS] == 1:
                _io.write(LUN, "60X,'PASS'/", [])
            else:
                _io.write(LUN, "60X,'FAIL'/", [])
    MBDCND = 2
    NBDCND = 1
    DPHI = PI/72.0
    ELMBDA = -(2.0*(1.0 - cos(DPHI))/(DPHI*DPHI))
    for I in range(1, MP1 + 1):
        F[I+N*48-1] = sin(THETA[I-1])
    for J in range(1, N + 1):
        for I in range(1, MP1 + 1):
            F[I+J*48-49] = 0.0
    hwscsp(([INTL], 0), ([TS], 0), ([TF], 0), ([M], 0), ([MBDCND], 0), ([BDTS], 0), (BDTF, 0), ([RS], 0), ([RF], 0), ([N], 0), ([NBDCND], 0), ([BDRS], 0), ([BDRF], 0), ([ELMBDA], 0), (F, 0), ([IDIMF], 0), (PERTRB_, 0), (IERROR_, 0), (W, 0))
    ERR = 0.0
    for I in range(1, MP1 + 1):
        SI = sin(THETA[I-1])
        for J in range(1, NP1 + 1):
            Z = abs(F[I+J*48-49] - R[J-1]*SI)
            if Z > ERR:
                ERR = Z
    if ERR > ERMAX:
        IPASS_[oIPASS] = 0
    if KPRINT == 0:
        return
    if KPRINT >= 2 or IPASS_[oIPASS] == 0:
        _io.write(LUN, "'1',20X,'SUBROUTINE HWSCSP EXAMPLE 2'///                          10X,'THE OUTPUT FROM THE NCAR CONTROL DATA 7600 WAS'//            32X,'IERROR = 0'/                                                 18X,'DISCRETIZATION ERROR = 5.86824E-05'/                         12X,'REQUIRED LENGTH OF W ARRAY = 775'//                          10X,'THE OUTPUT FROM YOUR COMPUTER IS'//                          32X,'IERROR =',I2/                                                18X,'DISCRETIZATION ERROR =',1PE12.5/                             12X,'REQUIRED LENGTH OF W ARRAY =',I4", [IERROR_[0], ERR, int(W[0])])
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "60X,'PASS'/", [])
        else:
            _io.write(LUN, "60X,'FAIL'/", [])
    return
