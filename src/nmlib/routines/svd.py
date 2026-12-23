from .._rt import _sign, sqrt
from .pythag import pythag

def svd(_NM, _M, _N, _A, _W, _MATU, _U, _MATV, _V, _IERR, _RV1):
    """Perform the singular value decomposition of a rectangular matrix."""
    NM = _NM[0][_NM[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    MATU = _MATU[0][_MATU[1]]
    MATV = _MATV[0][_MATV[1]]
    IERR_, oIERR = _IERR
    I = J = K = L = II = I1 = KK = K1 = LL = L1 = MN = ITS = 0
    C = F = G = H = S = X = Y = Z = SCALE = S1 = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    W_, oW_ = _W
    oW = oW_ - 1
    U_, oU_ = _U
    s1U = NM
    oU = oU_ - s1U - 1
    V_, oV_ = _V
    s1V = NM
    oV = oV_ - s1V - 1
    RV1_, oRV1_ = _RV1
    oRV1 = oRV1_ - 1
    _j = 0
    IERR_[oIERR] = 0
    _r1 = range(1, M + 1)
    for I in _r1:
        for J in range(1, N + 1):
            U_[oU+I+J*s1U] = A_[oA+I+J*s1A]
    else: I = _r1.start + len(_r1)*_r1.step
    G = 0.0
    SCALE = 0.0
    S1 = 0.0
    _r2 = range(1, N + 1)
    for I in _r2:
        _p3 = 0
        while True:
            if _p3 == 0:
                L = I + 1
                RV1_[oRV1+I] = SCALE*G
                G = 0.0
                S = 0.0
                SCALE = 0.0
                if not I > M:
                    _r4 = range(I, M + 1)
                    for K in _r4:
                        SCALE = SCALE + abs(U_[oU+K+I*s1U])
                    else: K = _r4.start + len(_r4)*_r4.step
                    if SCALE == 0.0:
                        _p3 = 210
                        continue
                    _r5 = range(I, M + 1)
                    for K in _r5:
                        U_[oU+K+I*s1U] = U_[oU+K+I*s1U]/SCALE
                        S = S + U_[oU+K+I*s1U]**2
                    else: K = _r5.start + len(_r5)*_r5.step
                    F = U_[oU+I+I*s1U]
                    G = -_sign(sqrt(S), F)
                    H = F*G - S
                    U_[oU+I+I*s1U] = F - G
                    if I != N:
                        for J in range(L, N + 1):
                            S = 0.0
                            _r6 = range(I, M + 1)
                            for K in _r6:
                                S = S + U_[oU+K+I*s1U]*U_[oU+K+J*s1U]
                            else: K = _r6.start + len(_r6)*_r6.step
                            F = S/H
                            _r7 = range(I, M + 1)
                            for K in _r7:
                                U_[oU+K+J*s1U] = U_[oU+K+J*s1U] + F*U_[oU+K+I*s1U]
                            else: K = _r7.start + len(_r7)*_r7.step
                    _r8 = range(I, M + 1)
                    for K in _r8:
                        U_[oU+K+I*s1U] = SCALE*U_[oU+K+I*s1U]
                    else: K = _r8.start + len(_r8)*_r8.step
                _p3 = 210
            if _p3 == 210:
                W_[oW+I] = SCALE*G
                G = 0.0
                S = 0.0
                SCALE = 0.0
                if not (I > M or I == N):
                    _r9 = range(L, N + 1)
                    for K in _r9:
                        SCALE = SCALE + abs(U_[oU+I+K*s1U])
                    else: K = _r9.start + len(_r9)*_r9.step
                    if SCALE == 0.0:
                        _p3 = 290
                        continue
                    _r10 = range(L, N + 1)
                    for K in _r10:
                        U_[oU+I+K*s1U] = U_[oU+I+K*s1U]/SCALE
                        S = S + U_[oU+I+K*s1U]**2
                    else: K = _r10.start + len(_r10)*_r10.step
                    F = U_[oU+I+L*s1U]
                    G = -_sign(sqrt(S), F)
                    H = F*G - S
                    U_[oU+I+L*s1U] = F - G
                    _r11 = range(L, N + 1)
                    for K in _r11:
                        RV1_[oRV1+K] = U_[oU+I+K*s1U]/H
                    else: K = _r11.start + len(_r11)*_r11.step
                    if I != M:
                        for J in range(L, M + 1):
                            S = 0.0
                            _r12 = range(L, N + 1)
                            for K in _r12:
                                S = S + U_[oU+J+K*s1U]*U_[oU+I+K*s1U]
                            else: K = _r12.start + len(_r12)*_r12.step
                            _r13 = range(L, N + 1)
                            for K in _r13:
                                U_[oU+J+K*s1U] = U_[oU+J+K*s1U] + S*RV1_[oRV1+K]
                            else: K = _r13.start + len(_r13)*_r13.step
                    _r14 = range(L, N + 1)
                    for K in _r14:
                        U_[oU+I+K*s1U] = SCALE*U_[oU+I+K*s1U]
                    else: K = _r14.start + len(_r14)*_r14.step
                _p3 = 290
            if _p3 == 290:
                S1 = max(S1, abs(W_[oW+I]) + abs(RV1_[oRV1+I]))
            break
    else: I = _r2.start + len(_r2)*_r2.step
    if MATV:
        for II in range(1, N + 1):
            I = N + 1 - II
            if I != N:
                if G != 0.0:
                    for J in range(L, N + 1):
                        V_[oV+J+I*s1V] = U_[oU+I+J*s1U]/U_[oU+I+L*s1U]/G
                    for J in range(L, N + 1):
                        S = 0.0
                        _r15 = range(L, N + 1)
                        for K in _r15:
                            S = S + U_[oU+I+K*s1U]*V_[oV+K+J*s1V]
                        else: K = _r15.start + len(_r15)*_r15.step
                        _r16 = range(L, N + 1)
                        for K in _r16:
                            V_[oV+K+J*s1V] = V_[oV+K+J*s1V] + S*V_[oV+K+I*s1V]
                        else: K = _r16.start + len(_r16)*_r16.step
                for J in range(L, N + 1):
                    V_[oV+I+J*s1V] = 0.0
                    V_[oV+J+I*s1V] = 0.0
            V_[oV+I+I*s1V] = 1.0
            G = RV1_[oRV1+I]
            L = I
    if MATU:
        MN = N
        if M < N:
            MN = M
        for II in range(1, MN + 1):
            I = MN + 1 - II
            L = I + 1
            G = W_[oW+I]
            if I != N:
                for J in range(L, N + 1):
                    U_[oU+I+J*s1U] = 0.0
            if G != 0.0:
                if I != MN:
                    for J in range(L, N + 1):
                        S = 0.0
                        _r17 = range(L, M + 1)
                        for K in _r17:
                            S = S + U_[oU+K+I*s1U]*U_[oU+K+J*s1U]
                        else: K = _r17.start + len(_r17)*_r17.step
                        F = S/U_[oU+I+I*s1U]/G
                        _r18 = range(I, M + 1)
                        for K in _r18:
                            U_[oU+K+J*s1U] = U_[oU+K+J*s1U] + F*U_[oU+K+I*s1U]
                        else: K = _r18.start + len(_r18)*_r18.step
                for J in range(I, M + 1):
                    U_[oU+J+I*s1U] = U_[oU+J+I*s1U]/G
            else:
                for J in range(I, M + 1):
                    U_[oU+J+I*s1U] = 0.0
            U_[oU+I+I*s1U] = U_[oU+I+I*s1U] + 1.0
    for KK in range(1, N + 1):
        K1 = N - KK
        K = K1 + 1
        ITS = 0
        while True:
            _p19 = 0
            while True:
                if _p19 == 0:
                    for LL in range(1, K + 1):
                        L1 = K - LL
                        L = L1 + 1
                        if S1 + abs(RV1_[oRV1+L]) == S1:
                            _p19 = 565
                            _j = 565
                            break
                        if S1 + abs(W_[oW+L1]) == S1:
                            _p19 = 540
                            _j = 540
                            break
                    if _j:
                        _j = 0; continue
                    _p19 = 540
                if _p19 == 540:
                    C = 0.0
                    S = 1.0
                    _r20 = range(L, K + 1)
                    for I in _r20:
                        F = S*RV1_[oRV1+I]
                        RV1_[oRV1+I] = C*RV1_[oRV1+I]
                        if S1 + abs(F) == S1:
                            _p19 = 565
                            _j = 565
                            break
                        G = W_[oW+I]
                        H = pythag(([F], 0), ([G], 0))
                        W_[oW+I] = H
                        C = G/H
                        S = -(F/H)
                        if MATU:
                            for J in range(1, M + 1):
                                Y = U_[oU+J+L1*s1U]
                                Z = U_[oU+J+I*s1U]
                                U_[oU+J+L1*s1U] = Y*C + Z*S
                                U_[oU+J+I*s1U] = -(Y*S) + Z*C
                    else: I = _r20.start + len(_r20)*_r20.step
                    if _j:
                        _j = 0; continue
                    _p19 = 565
                if _p19 == 565:
                    Z = W_[oW+K]
                    if L != K:
                        if ITS == 30:
                            IERR_[oIERR] = K
                            return
                        ITS = ITS + 1
                        X = W_[oW+L]
                        Y = W_[oW+K1]
                        G = RV1_[oRV1+K1]
                        H = RV1_[oRV1+K]
                        F = 0.5*((G + Z)/H*((G - Z)/Y) + Y/H - H/Y)
                        G = pythag(([F], 0), ([1.0], 0))
                        F = X - Z/X*Z + H/X*(Y/(F + _sign(G, F)) - H)
                        C = 1.0
                        S = 1.0
                        for I1 in range(L, K1 + 1):
                            I = I1 + 1
                            G = RV1_[oRV1+I]
                            Y = W_[oW+I]
                            H = S*G
                            G = C*G
                            Z = pythag(([F], 0), ([H], 0))
                            RV1_[oRV1+I1] = Z
                            C = F/Z
                            S = H/Z
                            F = X*C + G*S
                            G = -(X*S) + G*C
                            H = Y*S
                            Y = Y*C
                            if MATV:
                                for J in range(1, N + 1):
                                    X = V_[oV+J+I1*s1V]
                                    Z = V_[oV+J+I*s1V]
                                    V_[oV+J+I1*s1V] = X*C + Z*S
                                    V_[oV+J+I*s1V] = -(X*S) + Z*C
                            Z = pythag(([F], 0), ([H], 0))
                            W_[oW+I1] = Z
                            if Z != 0.0:
                                C = F/Z
                                S = H/Z
                            F = C*G + S*Y
                            X = -(S*G) + C*Y
                            if MATU:
                                for J in range(1, M + 1):
                                    Y = U_[oU+J+I1*s1U]
                                    Z = U_[oU+J+I*s1U]
                                    U_[oU+J+I1*s1U] = Y*C + Z*S
                                    U_[oU+J+I*s1U] = -(Y*S) + Z*C
                        RV1_[oRV1+L] = 0.0
                        RV1_[oRV1+K] = F
                        W_[oW+K] = X
                        _j = 520
                        break
                break
            if _j:
                _j = 0; continue
            break
        if not Z >= 0.0:
            W_[oW+K] = -Z
            if not MATV:
                continue
            for J in range(1, N + 1):
                V_[oV+J+K*s1V] = -V_[oV+J+K*s1V]
    return
