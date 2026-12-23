from .._rt import _io
from ..routines.hwscyl import hwscyl

def qxcyl(_LUN, _KPRINT, _IPASS):
    """"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    PERTRB_ = [0.0]
    IERROR_ = [0]
    IDIMF = M = MBDCND = N = NBDCND = MP1 = NP1 = I = J = 0
    ERMAX = A = B = C = D = ELMBDA = X = ERR = 0.0
    F = [0.0]*8685
    BDA = [0.0]*429
    BDB = [0.0]*429
    BDC = [0.0]*365
    BDD = [0.0]*365
    W = [0.0]*1700
    R = [0.0]*365
    Z = [0.0]*429
    if KPRINT >= 2:
        _io.write(LUN, "'1', 20X, 'SUBROUTINE HWSCYL EXAMPLE' //", [])
    IDIMF = 65
    ERMAX = 0.001
    A = 0.0
    B = 1.0
    M = 64
    MBDCND = 6
    C = 0.0
    D = 1.0
    N = 128
    NBDCND = 3
    ELMBDA = 0.0
    MP1 = M + 1
    NP1 = N + 1
    for I in range(1, MP1 + 1):
        R[I-1] = (I - 1)/64.0
    for J in range(1, NP1 + 1):
        Z[J-1] = (J - 1)/128.0
    for J in range(1, NP1 + 1):
        BDB[J-1] = 4.0*Z[J-1]**4
    for I in range(1, MP1 + 1):
        BDC[I-1] = 0.0
        BDD[I-1] = 4.0*R[I-1]**4
    for I in range(1, MP1 + 1):
        for J in range(1, NP1 + 1):
            F[I+J*65-66] = 4.0*R[I-1]**2*Z[J-1]**2*(4.0*Z[J-1]**2 + 3.0*R[I-1]**2)
    hwscyl(([A], 0), ([B], 0), ([M], 0), ([MBDCND], 0), (BDA, 0), (BDB, 0), ([C], 0), ([D], 0), ([N], 0), ([NBDCND], 0), (BDC, 0), (BDD, 0), ([ELMBDA], 0), (F, 0), ([IDIMF], 0), (PERTRB_, 0), (IERROR_, 0), (W, 0))
    X = 0.0
    for I in range(1, MP1 + 1):
        for J in range(1, NP1 + 1):
            X = X + F[I+J*65-66] - (R[I-1]*Z[J-1])**4
    X = X/(NP1*MP1)
    for I in range(1, MP1 + 1):
        for J in range(1, NP1 + 1):
            F[I+J*65-66] = F[I+J*65-66] - X
    ERR = 0.0
    for I in range(1, MP1 + 1):
        for J in range(1, NP1 + 1):
            X = abs(F[I+J*65-66] - (R[I-1]*Z[J-1])**4)
            if X > ERR:
                ERR = X
    IPASS_[oIPASS] = 1
    if ERR > ERMAX:
        IPASS_[oIPASS] = 0
    if KPRINT >= 3 or KPRINT >= 2 and IPASS_[oIPASS] == 0:
        _io.write(LUN, "10X, 'THE OUTPUT FROM YOUR COMPUTER IS' //                        32X, 'IERROR =', I2 /                                             32X, 'PERTRB =', E12.5 /                                          18X, 'DISCRETIZATION ERROR =', 1PE12.5 /                          12X, 'REQUIRED LENGTH OF W ARRAY = ', I4", [IERROR_[0], PERTRB_[0], ERR, int(W[0])])
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "25X, 'HWSCYL TEST PASSED' /", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "25X, 'HWSCYL TEST FAILED' /", [])
    return
