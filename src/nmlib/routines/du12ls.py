from .daxpy import daxpy
from .ddot import ddot
from .dnrm2 import dnrm2
from .dswap import dswap

def du12ls(_A, _MDA, _M, _N, _B, _MDB, _NB, _MODE, _KRANK, _RNORM, _H, _W, _IC, _IR):
    """Subsidiary to DLLSIA"""
    MDA = _MDA[0][_MDA[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    MDB = _MDB[0][_MDB[1]]
    NB = _NB[0][_NB[1]]
    MODE = _MODE[0][_MODE[1]]
    KRANK = _KRANK[0][_KRANK[1]]
    K = KP1 = JB = I = J = IJ = IM1 = NMK = 0
    TT = BB = 0.0
    A_, oA_ = _A
    s1A = MDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = MDB
    oB = oB_ - s1B - 1
    RNORM_, oRNORM_ = _RNORM
    oRNORM = oRNORM_ - 1
    H_, oH_ = _H
    oH = oH_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    IC_, oIC_ = _IC
    oIC = oIC_ - 1
    IR_, oIR_ = _IR
    oIR = oIR_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            K = KRANK
            KP1 = K + 1
            if not K > 0:
                for JB in range(1, NB + 1):
                    RNORM_[oRNORM+JB] = dnrm2(_M, (B_, oB+JB*s1B+1), ([1], 0))
                for JB in range(1, NB + 1):
                    _r2 = range(1, N + 1)
                    for I in _r2:
                        B_[oB+I+JB*s1B] = 0.0
                    else: I = _r2.start + len(_r2)*_r2.step
                return
            I = 0
            while True:
                I = I + 1
                if I != M:
                    J = IR_[oIR+I]
                    if J == I:
                        continue
                    if J < 0:
                        continue
                    IR_[oIR+I] = -IR_[oIR+I]
                    for JB in range(1, NB + 1):
                        RNORM_[oRNORM+JB] = B_[oB+I+JB*s1B]
                    IJ = I
                    while True:
                        for JB in range(1, NB + 1):
                            B_[oB+IJ+JB*s1B] = B_[oB+J+JB*s1B]
                        IJ = J
                        J = IR_[oIR+IJ]
                        IR_[oIR+IJ] = -IR_[oIR+IJ]
                        if J != I:
                            continue
                        break
                    for JB in range(1, NB + 1):
                        B_[oB+IJ+JB*s1B] = RNORM_[oRNORM+JB]
                    continue
                break
            _r3 = range(1, M + 1)
            for I in _r3:
                IR_[oIR+I] = abs(IR_[oIR+I])
            else: I = _r3.start + len(_r3)*_r3.step
            _r4 = range(1, K + 1)
            for J in _r4:
                TT = A_[oA+J+J*s1A]
                A_[oA+J+J*s1A] = H_[oH+J]
                _r5 = range(1, NB + 1)
                for I in _r5:
                    BB = -(ddot(([M - J + 1], 0), (A_, oA+J+J*s1A), ([1], 0), (B_, oB+J+I*s1B), ([1], 0))/H_[oH+J])
                    daxpy(([M - J + 1], 0), ([BB], 0), (A_, oA+J+J*s1A), ([1], 0), (B_, oB+J+I*s1B), ([1], 0))
                else: I = _r5.start + len(_r5)*_r5.step
                A_[oA+J+J*s1A] = TT
            else: J = _r4.start + len(_r4)*_r4.step
            for JB in range(1, NB + 1):
                RNORM_[oRNORM+JB] = dnrm2(([M - K], 0), (B_, oB+KP1+JB*s1B), ([1], 0))
            I = K
            while True:
                for JB in range(1, NB + 1):
                    B_[oB+I+JB*s1B] = B_[oB+I+JB*s1B]/A_[oA+I+I*s1A]
                if I != 1:
                    IM1 = I - 1
                    for JB in range(1, NB + 1):
                        daxpy(([IM1], 0), ([-B_[oB+I+JB*s1B]], 0), (A_, oA+I*s1A+1), ([1], 0), (B_, oB+JB*s1B+1), ([1], 0))
                    I = IM1
                    continue
                break
            if K != N:
                for JB in range(1, NB + 1):
                    _r6 = range(KP1, N + 1)
                    for I in _r6:
                        B_[oB+I+JB*s1B] = 0.0
                    else: I = _r6.start + len(_r6)*_r6.step
                if MODE == 1:
                    _p1 = 480
                    continue
                NMK = N - K
                for JB in range(1, NB + 1):
                    _r7 = range(1, K + 1)
                    for I in _r7:
                        TT = -(ddot(([NMK], 0), (A_, oA+I+KP1*s1A), _MDA, (B_, oB+KP1+JB*s1B), ([1], 0))/W_[oW+I])
                        TT = TT - B_[oB+I+JB*s1B]
                        daxpy(([NMK], 0), ([TT], 0), (A_, oA+I+KP1*s1A), _MDA, (B_, oB+KP1+JB*s1B), ([1], 0))
                        B_[oB+I+JB*s1B] = B_[oB+I+JB*s1B] + TT*W_[oW+I]
                    else: I = _r7.start + len(_r7)*_r7.step
            _p1 = 480
        if _p1 == 480:
            I = 0
            while True:
                I = I + 1
                if I == N:
                    _r8 = range(1, N + 1)
                    for I in _r8:
                        IC_[oIC+I] = abs(IC_[oIC+I])
                    else: I = _r8.start + len(_r8)*_r8.step
                    return
                J = IC_[oIC+I]
                if J == I:
                    continue
                if J < 0:
                    continue
                IC_[oIC+I] = -IC_[oIC+I]
                while True:
                    dswap(_NB, (B_, oB+J+s1B), _MDB, (B_, oB+I+s1B), _MDB)
                    IJ = IC_[oIC+J]
                    IC_[oIC+J] = -IC_[oIC+J]
                    J = IJ
                    if J == I:
                        _j = 482
                        break
                    continue
                if _j:
                    _j = 0; continue
                break
        break
