from .._rt import sqrt
from .h12 import h12
from .r1mach import r1mach
from .xermsg import xermsg

RELEPS_ = [0.0]

def hfti(_A, _MDA, _M, _N, _B, _MDB, _NB, _TAU, _KRANK, _RNORM, _H, _G, _IP):
    """Solve a linear least squares problems by performing a QR factorization of the matrix using Householder transformations."""
    MDA = _MDA[0][_MDA[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    MDB = _MDB[0][_MDB[1]]
    NB = _NB[0][_NB[1]]
    TAU = _TAU[0][_TAU[1]]
    KRANK_, oKRANK = _KRANK
    SM = DZERO = SZERO = FACTOR = HMAX = TMP = SM1 = 0.0
    K = LDIAG = NERR = IOPT = J = LMAX = L = I = KP1 = JB = II = IP1 = 0
    JJ = 0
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
    G_, oG_ = _G
    oG = oG_ - 1
    IP_, oIP_ = _IP
    oIP = oIP_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if RELEPS_[0] == 0:
                RELEPS_[0] = r1mach(([4], 0))
            SZERO = 0.0
            DZERO = 0.0
            FACTOR = 0.001
            K = 0
            LDIAG = min(M, N)
            if LDIAG <= 0:
                KRANK_[oKRANK] = K
                return
            if MDA < M:
                NERR = 1
                IOPT = 2
                xermsg((['SLATEC'], 0), (['HFTI'], 0), (['MDA.LT.M, PROBABLE ERROR.'], 0), ([NERR], 0), ([IOPT], 0))
                return
            if NB > 1 and max(M, N) > MDB:
                NERR = 2
                IOPT = 2
                xermsg((['SLATEC'], 0), (['HFTI'], 0), (['MDB.LT.MAX(M,N).AND.NB.GT.1. PROBABLE ERROR.'], 0), ([NERR], 0), ([IOPT], 0))
                return
            _r2 = range(1, LDIAG + 1)
            for J in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        if J != 1:
                            LMAX = J
                            _r4 = range(J, N + 1)
                            for L in _r4:
                                H_[oH+L] = H_[oH+L] - A_[oA+J+L*s1A-1]**2
                                if H_[oH+L] > H_[oH+LMAX]:
                                    LMAX = L
                            else: L = _r4.start + len(_r4)*_r4.step
                            if FACTOR*H_[oH+LMAX] > HMAX*RELEPS_[0]:
                                _p3 = 50
                                continue
                        LMAX = J
                        _r5 = range(J, N + 1)
                        for L in _r5:
                            H_[oH+L] = 0.0
                            _r6 = range(J, M + 1)
                            for I in _r6:
                                H_[oH+L] = H_[oH+L] + A_[oA+I+L*s1A]**2
                            else: I = _r6.start + len(_r6)*_r6.step
                            if H_[oH+L] > H_[oH+LMAX]:
                                LMAX = L
                        else: L = _r5.start + len(_r5)*_r5.step
                        HMAX = H_[oH+LMAX]
                        _p3 = 50
                    if _p3 == 50:
                        IP_[oIP+J] = LMAX
                        if IP_[oIP+J] != J:
                            _r7 = range(1, M + 1)
                            for I in _r7:
                                TMP = A_[oA+I+J*s1A]
                                A_[oA+I+J*s1A] = A_[oA+I+LMAX*s1A]
                                A_[oA+I+LMAX*s1A] = TMP
                            else: I = _r7.start + len(_r7)*_r7.step
                            H_[oH+LMAX] = H_[oH+J]
                        h12(([1], 0), ([J], 0), ([J + 1], 0), _M, (A_, oA+J*s1A+1), ([1], 0), (H_, oH+J), (A_, oA+(J + 1)*s1A+1), ([1], 0), _MDA, ([N - J], 0))
                        h12(([2], 0), ([J], 0), ([J + 1], 0), _M, (A_, oA+J*s1A+1), ([1], 0), (H_, oH+J), _B, ([1], 0), _MDB, _NB)
                    break
            else: J = _r2.start + len(_r2)*_r2.step
            _r8 = range(1, LDIAG + 1)
            for J in _r8:
                if abs(A_[oA+J+J*s1A]) <= TAU:
                    _p1 = 100
                    _j = 100
                    break
            else: J = _r8.start + len(_r8)*_r8.step
            if _j:
                _j = 0; continue
            K = LDIAG
            _p1 = 110
            continue
        if _p1 == 100:
            K = J - 1
            _p1 = 110
        if _p1 == 110:
            KP1 = K + 1
            if not NB <= 0:
                for JB in range(1, NB + 1):
                    TMP = SZERO
                    if not KP1 > M:
                        _r9 = range(KP1, M + 1)
                        for I in _r9:
                            TMP = TMP + B_[oB+I+JB*s1B]**2
                        else: I = _r9.start + len(_r9)*_r9.step
                    RNORM_[oRNORM+JB] = sqrt(TMP)
            if not K > 0:
                if NB <= 0:
                    KRANK_[oKRANK] = K
                    return
                for JB in range(1, NB + 1):
                    _r10 = range(1, N + 1)
                    for I in _r10:
                        B_[oB+I+JB*s1B] = SZERO
                    else: I = _r10.start + len(_r10)*_r10.step
                KRANK_[oKRANK] = K
                return
            if K != N:
                for II in range(1, K + 1):
                    I = KP1 - II
                    h12(([1], 0), ([I], 0), ([KP1], 0), _N, (A_, oA+I+s1A), _MDA, (G_, oG+I), _A, _MDA, ([1], 0), ([I - 1], 0))
            if NB <= 0:
                KRANK_[oKRANK] = K
                return
            for JB in range(1, NB + 1):
                _r11 = range(1, K + 1)
                for L in _r11:
                    SM = DZERO
                    I = KP1 - L
                    if I != K:
                        IP1 = I + 1
                        _r12 = range(IP1, K + 1)
                        for J in _r12:
                            SM = SM + A_[oA+I+J*s1A]*B_[oB+J+JB*s1B]
                        else: J = _r12.start + len(_r12)*_r12.step
                    SM1 = SM
                    B_[oB+I+JB*s1B] = (B_[oB+I+JB*s1B] - SM1)/A_[oA+I+I*s1A]
                else: L = _r11.start + len(_r11)*_r11.step
                if K != N:
                    _r13 = range(KP1, N + 1)
                    for J in _r13:
                        B_[oB+J+JB*s1B] = SZERO
                    else: J = _r13.start + len(_r13)*_r13.step
                    _r14 = range(1, K + 1)
                    for I in _r14:
                        h12(([2], 0), ([I], 0), ([KP1], 0), _N, (A_, oA+I+s1A), _MDA, (G_, oG+I), (B_, oB+JB*s1B+1), ([1], 0), _MDB, ([1], 0))
                    else: I = _r14.start + len(_r14)*_r14.step
                for JJ in range(1, LDIAG + 1):
                    J = LDIAG + 1 - JJ
                    if IP_[oIP+J] != J:
                        L = IP_[oIP+J]
                        TMP = B_[oB+L+JB*s1B]
                        B_[oB+L+JB*s1B] = B_[oB+J+JB*s1B]
                        B_[oB+J+JB*s1B] = TMP
            KRANK_[oKRANK] = K
            return
        break
