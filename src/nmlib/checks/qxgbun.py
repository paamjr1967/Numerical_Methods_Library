from .._rt import _io, sin
from ..routines.genbun import genbun
from ..routines.pimach import pimach

def qxgbun(_LUN, _KPRINT, _IPASS):
    """"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERROR_ = [0]
    ERMAX = DELTAX = PI = DUM = DELTAY = S = T = DYSQ = ERR = Z = 0.0
    IDIMY = MPEROD = M = NPEROD = N = I = J = MM1 = 0
    F = [0.0]*3550
    A = [0.0]*320
    B = [0.0]*320
    C = [0.0]*320
    W = [0.0]*1500
    X = [0.0]*320
    Y = [0.0]*420
    ERMAX = 0.01
    IDIMY = 25
    MPEROD = 1
    M = 20
    DELTAX = 1.0/M
    NPEROD = 0
    N = 120
    PI = pimach(([DUM], 0))
    DELTAY = 2.0*PI/N
    for I in range(1, M + 1):
        X[I-1] = (I - 1)*DELTAX
    for J in range(1, N + 1):
        Y[J-1] = -PI + (J - 1)*DELTAY
    S = (DELTAY/DELTAX)**2
    T = S*DELTAX
    A[0] = 0.0
    B[0] = -(2.0*S)
    C[0] = 2.0*S
    for I in range(2, M + 1):
        A[I-1] = (1.0 + X[I-1])**2*S + (1.0 + X[I-1])*T
        C[I-1] = (1.0 + X[I-1])**2*S - (1.0 + X[I-1])*T
        B[I-1] = -(2.0*(1.0 + X[I-1])**2*S)
    C[M-1] = 0.0
    DYSQ = DELTAY*DELTAY
    for J in range(1, N + 1):
        F[J*25-25] = DYSQ*(11.0 + 8.0/DELTAX)*sin(Y[J-1])
    MM1 = M - 1
    for I in range(2, MM1 + 1):
        for J in range(1, N + 1):
            F[I+J*25-26] = DYSQ*3.0*(1.0 + X[I-1])**4*sin(Y[J-1])
    for J in range(1, N + 1):
        F[M+J*25-26] = DYSQ*(3.0*(1.0 + X[M-1])**4 - 16.0*((1.0 + X[M-1])/DELTAX)**2 + 16.0*(1.0 + X[M-1])/DELTAX)*sin(Y[J-1])
    genbun(([NPEROD], 0), ([N], 0), ([MPEROD], 0), ([M], 0), (A, 0), (B, 0), (C, 0), ([IDIMY], 0), (F, 0), (IERROR_, 0), (W, 0))
    ERR = 0.0
    for I in range(1, M + 1):
        for J in range(1, N + 1):
            Z = abs(F[I+J*25-26] - (1.0 + X[I-1])**4*sin(Y[J-1]))
            if Z > ERR:
                ERR = Z
    IPASS_[oIPASS] = 1
    if ERR > ERMAX:
        IPASS_[oIPASS] = 0
    if KPRINT == 0:
        return
    if KPRINT >= 2 or IPASS_[oIPASS] == 0:
        _io.write(LUN, "'1',20X,'SUBROUTINE GENBUN EXAMPLE'///                            10X,'THE OUTPUT FROM THE NCAR CONTROL DATA 7600 WAS'//            32X,'IERROR = 0'/                                                 18X,'DISCRETIZATION ERROR = 7.94113E-03'/                         12X,'REQUIRED LENGTH OF W ARRAY = 740'//                          10X,'THE OUTPUT FROM YOUR COMPUTER IS'//                          32X,'IERROR =',I2/                                                18X,'DISCRETIZATION ERROR =',1PE12.5/                             12X,'REQUIRED LENGTH OF W ARRAY =',I4", [IERROR_[0], ERR, int(W[0])])
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "60X,'PASS'/", [])
        else:
            _io.write(LUN, "60X,'FAIL'/", [])
    return
