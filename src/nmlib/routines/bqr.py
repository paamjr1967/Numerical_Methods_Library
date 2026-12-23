from .._rt import _sign, sqrt
from .pythag import pythag

def bqr(_NM, _N, _MB, _A, _T, _R, _IERR, _NV, _RV):
    """Compute some of the eigenvalues of a real symmetric matrix using the QR method with shifts of origin."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MB = _MB[0][_MB[1]]
    T_, oT = _T
    R_, oR = _R
    IERR_, oIERR = _IERR
    NV = _NV[0][_NV[1]]
    I = J = K = L = M = II = IK = JK = JM = KJ = KK = KM = 0
    LL = MK = MN = MZ = M1 = M2 = M3 = M4 = NI = ITS = KJ1 = M21 = 0
    M31 = IMULT = 0
    F = G = Q = S = SCALE = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    RV_, oRV_ = _RV
    oRV = oRV_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            M1 = min(MB, N)
            M = M1 - 1
            M2 = M + M
            M21 = M2 + 1
            M3 = M21 + M
            M31 = M3 + 1
            M4 = M31 + M2
            MN = M + N
            MZ = MB - M1
            ITS = 0
            while True:
                G = A_[oA+N+MB*s1A]
                if M != 0:
                    F = 0.0
                    _r2 = range(1, M + 1)
                    for K in _r2:
                        MK = K + MZ
                        F = F + abs(A_[oA+N+MK*s1A])
                    else: K = _r2.start + len(_r2)*_r2.step
                    if ITS == 0 and F > R_[oR]:
                        R_[oR] = F
                    if R_[oR] + F <= R_[oR]:
                        _p1 = 360
                        _j = 360
                        break
                    if ITS == 30:
                        IERR_[oIERR] = N
                        return
                    ITS = ITS + 1
                    if not (F > 0.25*R_[oR] and ITS < 5):
                        F = A_[oA+N+(MB - 1)*s1A]
                        if F != 0.0:
                            Q = (A_[oA+N+MB*s1A-1] - G)/(2.0*F)
                            S = pythag(([Q], 0), ([1.0], 0))
                            G = G - F/(Q + _sign(S, Q))
                        T_[oT] = T_[oT] + G
                        _r3 = range(1, N + 1)
                        for I in _r3:
                            A_[oA+I+MB*s1A] = A_[oA+I+MB*s1A] - G
                        else: I = _r3.start + len(_r3)*_r3.step
                    _r4 = range(M31, M4 + 1)
                    for K in _r4:
                        RV_[oRV+K] = 0.0
                    else: K = _r4.start + len(_r4)*_r4.step
                    for II in range(1, MN + 1):
                        _p5 = 0
                        while True:
                            if _p5 == 0:
                                I = II - M
                                NI = N - II
                                if NI < 0:
                                    _p5 = 230
                                    continue
                                L = max(1, 2 - I)
                                _r6 = range(1, M3 + 1)
                                for K in _r6:
                                    RV_[oRV+K] = 0.0
                                else: K = _r6.start + len(_r6)*_r6.step
                                _r7 = range(L, M1 + 1)
                                for K in _r7:
                                    KM = K + M
                                    MK = K + MZ
                                    RV_[oRV+KM] = A_[oA+II+MK*s1A]
                                else: K = _r7.start + len(_r7)*_r7.step
                                LL = min(M, NI)
                                if LL != 0:
                                    _r8 = range(1, LL + 1)
                                    for K in _r8:
                                        KM = K + M21
                                        IK = II + K
                                        MK = MB - K
                                        RV_[oRV+KM] = A_[oA+IK+MK*s1A]
                                    else: K = _r8.start + len(_r8)*_r8.step
                                LL = M2
                                IMULT = 0
                                _p5 = 140
                            if _p5 == 140:
                                KJ = M4 - M1
                                for J in range(1, LL + 1):
                                    KJ = KJ + M1
                                    JM = J + M3
                                    if RV_[oRV+JM] != 0.0:
                                        F = 0.0
                                        _r9 = range(1, M1 + 1)
                                        for K in _r9:
                                            KJ = KJ + 1
                                            JK = J + K - 1
                                            F = F + RV_[oRV+KJ]*RV_[oRV+JK]
                                        else: K = _r9.start + len(_r9)*_r9.step
                                        F = F/RV_[oRV+JM]
                                        KJ = KJ - M1
                                        _r10 = range(1, M1 + 1)
                                        for K in _r10:
                                            KJ = KJ + 1
                                            JK = J + K - 1
                                            RV_[oRV+JK] = RV_[oRV+JK] - RV_[oRV+KJ]*F
                                        else: K = _r10.start + len(_r10)*_r10.step
                                        KJ = KJ - M1
                                if IMULT != 0:
                                    _p5 = 280
                                    continue
                                F = RV_[oRV+M21]
                                S = 0.0
                                RV_[oRV+M4] = 0.0
                                SCALE = 0.0
                                _r11 = range(M21, M3 + 1)
                                for K in _r11:
                                    SCALE = SCALE + abs(RV_[oRV+K])
                                else: K = _r11.start + len(_r11)*_r11.step
                                if SCALE != 0.0:
                                    _r12 = range(M21, M3 + 1)
                                    for K in _r12:
                                        S = S + (RV_[oRV+K]/SCALE)**2
                                    else: K = _r12.start + len(_r12)*_r12.step
                                    S = SCALE*SCALE*S
                                    G = -_sign(sqrt(S), F)
                                    RV_[oRV+M21] = G
                                    RV_[oRV+M4] = S - F*G
                                    KJ = M4 + M2*M1 + 1
                                    RV_[oRV+KJ] = F - G
                                    _r13 = range(2, M1 + 1)
                                    for K in _r13:
                                        KJ = KJ + 1
                                        KM = K + M2
                                        RV_[oRV+KJ] = RV_[oRV+KM]
                                    else: K = _r13.start + len(_r13)*_r13.step
                                _r14 = range(L, M1 + 1)
                                for K in _r14:
                                    KM = K + M
                                    MK = K + MZ
                                    A_[oA+II+MK*s1A] = RV_[oRV+KM]
                                else: K = _r14.start + len(_r14)*_r14.step
                                _p5 = 230
                            if _p5 == 230:
                                L = max(1, M1 + 1 - I)
                                if I <= 0:
                                    _p5 = 300
                                    continue
                                _r15 = range(1, M21 + 1)
                                for K in _r15:
                                    RV_[oRV+K] = 0.0
                                else: K = _r15.start + len(_r15)*_r15.step
                                LL = min(M1, NI + M1)
                                for KK in range(1, LL + 1):
                                    K = KK - 1
                                    KM = K + M1
                                    IK = I + K
                                    MK = MB - K
                                    RV_[oRV+KM] = A_[oA+IK+MK*s1A]
                                LL = M1
                                IMULT = 1
                                _p5 = 140
                                continue
                            if _p5 == 280:
                                _r16 = range(L, M1 + 1)
                                for K in _r16:
                                    MK = K + MZ
                                    A_[oA+I+MK*s1A] = RV_[oRV+K]
                                else: K = _r16.start + len(_r16)*_r16.step
                                _p5 = 300
                            if _p5 == 300:
                                if L > 1:
                                    L = L - 1
                                KJ1 = M4 + L*M1
                                for J in range(L, M2 + 1):
                                    JM = J + M3
                                    RV_[oRV+JM] = RV_[oRV+JM+1]
                                    _r17 = range(1, M1 + 1)
                                    for K in _r17:
                                        KJ1 = KJ1 + 1
                                        KJ = KJ1 - M1
                                        RV_[oRV+KJ] = RV_[oRV+KJ1]
                                    else: K = _r17.start + len(_r17)*_r17.step
                            break
                    continue
                break
            if _j:
                _j = 0; continue
            _p1 = 360
        if _p1 == 360:
            T_[oT] = T_[oT] + G
            _r18 = range(1, N + 1)
            for I in _r18:
                A_[oA+I+MB*s1A] = A_[oA+I+MB*s1A] - G
            else: I = _r18.start + len(_r18)*_r18.step
            _r19 = range(1, M1 + 1)
            for K in _r19:
                MK = K + MZ
                A_[oA+N+MK*s1A] = 0.0
            else: K = _r19.start + len(_r19)*_r19.step
            return
        break
