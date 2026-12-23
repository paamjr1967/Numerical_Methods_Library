from .._rt import _sign, sqrt
from .pythag import pythag

def minfit(_NM, _M, _N, _A, _W, _IP, _B, _IERR, _RV1):
    """Compute the singular value decomposition of a rectangular matrix and solve the related linear least squares problem."""
    NM = _NM[0][_NM[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    IP = _IP[0][_IP[1]]
    IERR_, oIERR = _IERR
    I = J = K = L = II = I1 = KK = K1 = LL = L1 = M1 = ITS = 0
    C = F = G = H = S = X = Y = Z = SCALE = S1 = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    W_, oW_ = _W
    oW = oW_ - 1
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    RV1_, oRV1_ = _RV1
    oRV1 = oRV1_ - 1
    _j = 0
    IERR_[oIERR] = 0
    G = 0.0
    SCALE = 0.0
    S1 = 0.0
    _r1 = range(1, N + 1)
    for I in _r1:
        _p2 = 0
        while True:
            if _p2 == 0:
                L = I + 1
                RV1_[oRV1+I] = SCALE*G
                G = 0.0
                S = 0.0
                SCALE = 0.0
                if not I > M:
                    _r3 = range(I, M + 1)
                    for K in _r3:
                        SCALE = SCALE + abs(A_[oA+K+I*s1A])
                    else: K = _r3.start + len(_r3)*_r3.step
                    if SCALE == 0.0:
                        _p2 = 210
                        continue
                    _r4 = range(I, M + 1)
                    for K in _r4:
                        A_[oA+K+I*s1A] = A_[oA+K+I*s1A]/SCALE
                        S = S + A_[oA+K+I*s1A]**2
                    else: K = _r4.start + len(_r4)*_r4.step
                    F = A_[oA+I+I*s1A]
                    G = -_sign(sqrt(S), F)
                    H = F*G - S
                    A_[oA+I+I*s1A] = F - G
                    if I != N:
                        for J in range(L, N + 1):
                            S = 0.0
                            _r5 = range(I, M + 1)
                            for K in _r5:
                                S = S + A_[oA+K+I*s1A]*A_[oA+K+J*s1A]
                            else: K = _r5.start + len(_r5)*_r5.step
                            F = S/H
                            _r6 = range(I, M + 1)
                            for K in _r6:
                                A_[oA+K+J*s1A] = A_[oA+K+J*s1A] + F*A_[oA+K+I*s1A]
                            else: K = _r6.start + len(_r6)*_r6.step
                    if IP != 0:
                        for J in range(1, IP + 1):
                            S = 0.0
                            _r7 = range(I, M + 1)
                            for K in _r7:
                                S = S + A_[oA+K+I*s1A]*B_[oB+K+J*s1B]
                            else: K = _r7.start + len(_r7)*_r7.step
                            F = S/H
                            _r8 = range(I, M + 1)
                            for K in _r8:
                                B_[oB+K+J*s1B] = B_[oB+K+J*s1B] + F*A_[oA+K+I*s1A]
                            else: K = _r8.start + len(_r8)*_r8.step
                    _r9 = range(I, M + 1)
                    for K in _r9:
                        A_[oA+K+I*s1A] = SCALE*A_[oA+K+I*s1A]
                    else: K = _r9.start + len(_r9)*_r9.step
                _p2 = 210
            if _p2 == 210:
                W_[oW+I] = SCALE*G
                G = 0.0
                S = 0.0
                SCALE = 0.0
                if not (I > M or I == N):
                    _r10 = range(L, N + 1)
                    for K in _r10:
                        SCALE = SCALE + abs(A_[oA+I+K*s1A])
                    else: K = _r10.start + len(_r10)*_r10.step
                    if SCALE == 0.0:
                        _p2 = 290
                        continue
                    _r11 = range(L, N + 1)
                    for K in _r11:
                        A_[oA+I+K*s1A] = A_[oA+I+K*s1A]/SCALE
                        S = S + A_[oA+I+K*s1A]**2
                    else: K = _r11.start + len(_r11)*_r11.step
                    F = A_[oA+I+L*s1A]
                    G = -_sign(sqrt(S), F)
                    H = F*G - S
                    A_[oA+I+L*s1A] = F - G
                    _r12 = range(L, N + 1)
                    for K in _r12:
                        RV1_[oRV1+K] = A_[oA+I+K*s1A]/H
                    else: K = _r12.start + len(_r12)*_r12.step
                    if I != M:
                        for J in range(L, M + 1):
                            S = 0.0
                            _r13 = range(L, N + 1)
                            for K in _r13:
                                S = S + A_[oA+J+K*s1A]*A_[oA+I+K*s1A]
                            else: K = _r13.start + len(_r13)*_r13.step
                            _r14 = range(L, N + 1)
                            for K in _r14:
                                A_[oA+J+K*s1A] = A_[oA+J+K*s1A] + S*RV1_[oRV1+K]
                            else: K = _r14.start + len(_r14)*_r14.step
                    _r15 = range(L, N + 1)
                    for K in _r15:
                        A_[oA+I+K*s1A] = SCALE*A_[oA+I+K*s1A]
                    else: K = _r15.start + len(_r15)*_r15.step
                _p2 = 290
            if _p2 == 290:
                S1 = max(S1, abs(W_[oW+I]) + abs(RV1_[oRV1+I]))
            break
    else: I = _r1.start + len(_r1)*_r1.step
    for II in range(1, N + 1):
        I = N + 1 - II
        if I != N:
            if G != 0.0:
                for J in range(L, N + 1):
                    A_[oA+J+I*s1A] = A_[oA+I+J*s1A]/A_[oA+I+L*s1A]/G
                for J in range(L, N + 1):
                    S = 0.0
                    _r16 = range(L, N + 1)
                    for K in _r16:
                        S = S + A_[oA+I+K*s1A]*A_[oA+K+J*s1A]
                    else: K = _r16.start + len(_r16)*_r16.step
                    _r17 = range(L, N + 1)
                    for K in _r17:
                        A_[oA+K+J*s1A] = A_[oA+K+J*s1A] + S*A_[oA+K+I*s1A]
                    else: K = _r17.start + len(_r17)*_r17.step
            for J in range(L, N + 1):
                A_[oA+I+J*s1A] = 0.0
                A_[oA+J+I*s1A] = 0.0
        A_[oA+I+I*s1A] = 1.0
        G = RV1_[oRV1+I]
        L = I
    if not (M >= N or IP == 0):
        M1 = M + 1
        _r18 = range(M1, N + 1)
        for I in _r18:
            for J in range(1, IP + 1):
                B_[oB+I+J*s1B] = 0.0
        else: I = _r18.start + len(_r18)*_r18.step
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
                        if IP != 0:
                            for J in range(1, IP + 1):
                                Y = B_[oB+L1+J*s1B]
                                Z = B_[oB+I+J*s1B]
                                B_[oB+L1+J*s1B] = Y*C + Z*S
                                B_[oB+I+J*s1B] = -(Y*S) + Z*C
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
                            for J in range(1, N + 1):
                                X = A_[oA+J+I1*s1A]
                                Z = A_[oA+J+I*s1A]
                                A_[oA+J+I1*s1A] = X*C + Z*S
                                A_[oA+J+I*s1A] = -(X*S) + Z*C
                            Z = pythag(([F], 0), ([H], 0))
                            W_[oW+I1] = Z
                            if Z != 0.0:
                                C = F/Z
                                S = H/Z
                            F = C*G + S*Y
                            X = -(S*G) + C*Y
                            if IP != 0:
                                for J in range(1, IP + 1):
                                    Y = B_[oB+I1+J*s1B]
                                    Z = B_[oB+I+J*s1B]
                                    B_[oB+I1+J*s1B] = Y*C + Z*S
                                    B_[oB+I+J*s1B] = -(Y*S) + Z*C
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
            for J in range(1, N + 1):
                A_[oA+J+K*s1A] = -A_[oA+J+K*s1A]
    return
