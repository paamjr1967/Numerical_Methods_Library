from .._rt import _sign, sqrt

def qzit(_NM, _N, _A, _B, _EPS1, _MATZ, _Z, _IERR):
    """The second step of the QZ algorithm for generalized eigenproblems.  Accepts an upper Hessenberg and an upper triangular matrix and reduces the former to quasi-triangular form while preserving the form of the latter.  Usually preceded by QZHES and followed by QZVAL and QZVEC."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    EPS1 = _EPS1[0][_EPS1[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    I = J = K = L = EN = K1 = K2 = LD = LL = L1 = NA = ISH = 0
    ITN = ITS = KM1 = LM1 = ENM2 = LOR1 = ENORN = 0
    R = S = T = A1 = A2 = A3 = EP = SH = U1 = U2 = U3 = V1 = 0.0
    V2 = V3 = ANI = A11 = A12 = A21 = A22 = A33 = A34 = A43 = A44 = BNI = 0.0
    B11 = B12 = B22 = B33 = B34 = B44 = EPSA = EPSB = ANORM = BNORM = 0.0
    NOTLAS = False
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _j = 0
    IERR_[oIERR] = 0
    ANORM = 0.0
    BNORM = 0.0
    for I in range(1, N + 1):
        ANI = 0.0
        if I != 1:
            ANI = abs(A_[oA+I+(I - 1)*s1A])
        BNI = 0.0
        for J in range(I, N + 1):
            ANI = ANI + abs(A_[oA+I+J*s1A])
            BNI = BNI + abs(B_[oB+I+J*s1B])
        if ANI > ANORM:
            ANORM = ANI
        if BNI > BNORM:
            BNORM = BNI
    if ANORM == 0.0:
        ANORM = 1.0
    if BNORM == 0.0:
        BNORM = 1.0
    EP = EPS1
    if not EP > 0.0:
        EP = 1.0
        while True:
            EP = EP/2.0
            if 1.0 + EP > 1.0:
                continue
            break
    EPSA = EP*ANORM
    EPSB = EP*BNORM
    LOR1 = 1
    ENORN = N
    EN = N
    ITN = 30*N
    while True:
        if not EN <= 2:
            _p1 = 0
            while True:
                if _p1 == 0:
                    if not MATZ:
                        ENORN = EN
                    ITS = 0
                    NA = EN - 1
                    ENM2 = NA - 1
                    while True:
                        _p2 = 0
                        while True:
                            if _p2 == 0:
                                ISH = 2
                                _r3 = range(1, EN + 1)
                                for LL in _r3:
                                    LM1 = EN - LL
                                    L = LM1 + 1
                                    if L == 1:
                                        _p2 = 95
                                        _j = 95
                                        break
                                    if abs(A_[oA+L+LM1*s1A]) <= EPSA:
                                        _p2 = 90
                                        _j = 90
                                        break
                                else: LL = _r3.start + len(_r3)*_r3.step
                                if _j:
                                    _j = 0; continue
                                _p2 = 90
                            if _p2 == 90:
                                A_[oA+L+LM1*s1A] = 0.0
                                if not L < NA:
                                    EN = LM1
                                    _j = 60
                                    break
                                _p2 = 95
                            if _p2 == 95:
                                LD = L
                                while True:
                                    L1 = L + 1
                                    B11 = B_[oB+L+L*s1B]
                                    if not abs(B11) > EPSB:
                                        B_[oB+L+L*s1B] = 0.0
                                        S = abs(A_[oA+L+L*s1A]) + abs(A_[oA+L1+L*s1A])
                                        U1 = A_[oA+L+L*s1A]/S
                                        U2 = A_[oA+L1+L*s1A]/S
                                        R = _sign(sqrt(U1*U1 + U2*U2), U1)
                                        V1 = -((U1 + R)/R)
                                        V2 = -(U2/R)
                                        U2 = V2/V1
                                        for J in range(L, ENORN + 1):
                                            T = A_[oA+L+J*s1A] + U2*A_[oA+L1+J*s1A]
                                            A_[oA+L+J*s1A] = A_[oA+L+J*s1A] + T*V1
                                            A_[oA+L1+J*s1A] = A_[oA+L1+J*s1A] + T*V2
                                            T = B_[oB+L+J*s1B] + U2*B_[oB+L1+J*s1B]
                                            B_[oB+L+J*s1B] = B_[oB+L+J*s1B] + T*V1
                                            B_[oB+L1+J*s1B] = B_[oB+L1+J*s1B] + T*V2
                                        if L != 1:
                                            A_[oA+L+LM1*s1A] = -A_[oA+L+LM1*s1A]
                                        LM1 = L
                                        L = L1
                                        _p2 = 90
                                        _j = 90
                                        break
                                    A11 = A_[oA+L+L*s1A]/B11
                                    A21 = A_[oA+L1+L*s1A]/B11
                                    if ISH != 1:
                                        if ITN == 0:
                                            _p1 = 1000
                                            _j = 1000
                                            break
                                        if ITS == 10:
                                            _p2 = 155
                                            _j = 155
                                            break
                                        B22 = B_[oB+L1+L1*s1B]
                                        if abs(B22) < EPSB:
                                            B22 = EPSB
                                        B33 = B_[oB+NA+NA*s1B]
                                        if abs(B33) < EPSB:
                                            B33 = EPSB
                                        B44 = B_[oB+EN+EN*s1B]
                                        if abs(B44) < EPSB:
                                            B44 = EPSB
                                        A33 = A_[oA+NA+NA*s1A]/B33
                                        A34 = A_[oA+NA+EN*s1A]/B44
                                        A43 = A_[oA+EN+NA*s1A]/B33
                                        A44 = A_[oA+EN+EN*s1A]/B44
                                        B34 = B_[oB+NA+EN*s1B]/B44
                                        T = 0.5*(A43*B34 - A33 - A44)
                                        R = T*T + A34*A43 - A33*A44
                                        if R < 0.0:
                                            _p2 = 150
                                            _j = 150
                                            break
                                        ISH = 1
                                        R = sqrt(R)
                                        SH = -T + R
                                        S = -T - R
                                        if abs(S - A44) < abs(SH - A44):
                                            SH = S
                                        _r4 = range(LD, ENM2 + 1)
                                        for LL in _r4:
                                            L = ENM2 + LD - LL
                                            if L == LD:
                                                _p2 = 140
                                                _j = 140
                                                break
                                            LM1 = L - 1
                                            L1 = L + 1
                                            T = A_[oA+L+L*s1A]
                                            if abs(B_[oB+L+L*s1B]) > EPSB:
                                                T = T - SH*B_[oB+L+L*s1B]
                                            if abs(A_[oA+L+LM1*s1A]) <= abs(T/A_[oA+L1+L*s1A])*EPSA:
                                                _j = 100
                                                break
                                        else: LL = _r4.start + len(_r4)*_r4.step
                                        if _j in (100,):
                                            _j = 0; continue
                                        if _j: break
                                    break
                                if _j in (90, 140, 150, 155,):
                                    _j = 0; continue
                                if _j: break
                                _p2 = 140
                            if _p2 == 140:
                                A1 = A11 - SH
                                A2 = A21
                                if L != LD:
                                    A_[oA+L+LM1*s1A] = -A_[oA+L+LM1*s1A]
                                _p2 = 160
                                continue
                            if _p2 == 150:
                                A12 = A_[oA+L+L1*s1A]/B22
                                A22 = A_[oA+L1+L1*s1A]/B22
                                B12 = B_[oB+L+L1*s1B]/B22
                                A1 = ((A33 - A11)*(A44 - A11) - A34*A43 + A43*B34*A11)/A21 + A12 - A11*B12
                                A2 = A22 - A11 - A21*B12 - (A33 - A11) - (A44 - A11) + A43*B34
                                A3 = A_[oA+L1+L1*s1A+1]/B22
                                _p2 = 160
                                continue
                            if _p2 == 155:
                                A1 = 0.0
                                A2 = 1.0
                                A3 = 1.1605
                                _p2 = 160
                            if _p2 == 160:
                                ITS = ITS + 1
                                ITN = ITN - 1
                                if not MATZ:
                                    LOR1 = LD
                                for K in range(L, NA + 1):
                                    _p5 = 0
                                    while True:
                                        if _p5 == 0:
                                            NOTLAS = K != NA and ISH == 2
                                            K1 = K + 1
                                            K2 = K + 2
                                            KM1 = max(K - 1, L)
                                            LL = min(EN, K1 + ISH)
                                            if not NOTLAS:
                                                if K != L:
                                                    A1 = A_[oA+K+KM1*s1A]
                                                    A2 = A_[oA+K1+KM1*s1A]
                                                S = abs(A1) + abs(A2)
                                                if S == 0.0:
                                                    _j = 70
                                                    break
                                                U1 = A1/S
                                                U2 = A2/S
                                                R = _sign(sqrt(U1*U1 + U2*U2), U1)
                                                V1 = -((U1 + R)/R)
                                                V2 = -(U2/R)
                                                U2 = V2/V1
                                                for J in range(KM1, ENORN + 1):
                                                    T = A_[oA+K+J*s1A] + U2*A_[oA+K1+J*s1A]
                                                    A_[oA+K+J*s1A] = A_[oA+K+J*s1A] + T*V1
                                                    A_[oA+K1+J*s1A] = A_[oA+K1+J*s1A] + T*V2
                                                    T = B_[oB+K+J*s1B] + U2*B_[oB+K1+J*s1B]
                                                    B_[oB+K+J*s1B] = B_[oB+K+J*s1B] + T*V1
                                                    B_[oB+K1+J*s1B] = B_[oB+K1+J*s1B] + T*V2
                                                if K != L:
                                                    A_[oA+K1+KM1*s1A] = 0.0
                                            else:
                                                if K != L:
                                                    A1 = A_[oA+K+KM1*s1A]
                                                    A2 = A_[oA+K1+KM1*s1A]
                                                    A3 = A_[oA+K2+KM1*s1A]
                                                S = abs(A1) + abs(A2) + abs(A3)
                                                if S == 0.0:
                                                    _j = 260
                                                    break
                                                U1 = A1/S
                                                U2 = A2/S
                                                U3 = A3/S
                                                R = _sign(sqrt(U1*U1 + U2*U2 + U3*U3), U1)
                                                V1 = -((U1 + R)/R)
                                                V2 = -(U2/R)
                                                V3 = -(U3/R)
                                                U2 = V2/V1
                                                U3 = V3/V1
                                                for J in range(KM1, ENORN + 1):
                                                    T = A_[oA+K+J*s1A] + U2*A_[oA+K1+J*s1A] + U3*A_[oA+K2+J*s1A]
                                                    A_[oA+K+J*s1A] = A_[oA+K+J*s1A] + T*V1
                                                    A_[oA+K1+J*s1A] = A_[oA+K1+J*s1A] + T*V2
                                                    A_[oA+K2+J*s1A] = A_[oA+K2+J*s1A] + T*V3
                                                    T = B_[oB+K+J*s1B] + U2*B_[oB+K1+J*s1B] + U3*B_[oB+K2+J*s1B]
                                                    B_[oB+K+J*s1B] = B_[oB+K+J*s1B] + T*V1
                                                    B_[oB+K1+J*s1B] = B_[oB+K1+J*s1B] + T*V2
                                                    B_[oB+K2+J*s1B] = B_[oB+K2+J*s1B] + T*V3
                                                if K != L:
                                                    A_[oA+K1+KM1*s1A] = 0.0
                                                    A_[oA+K2+KM1*s1A] = 0.0
                                                S = abs(B_[oB+K2+K2*s1B]) + abs(B_[oB+K2+K1*s1B]) + abs(B_[oB+K2+K*s1B])
                                                if S == 0.0:
                                                    _p5 = 240
                                                    continue
                                                U1 = B_[oB+K2+K2*s1B]/S
                                                U2 = B_[oB+K2+K1*s1B]/S
                                                U3 = B_[oB+K2+K*s1B]/S
                                                R = _sign(sqrt(U1*U1 + U2*U2 + U3*U3), U1)
                                                V1 = -((U1 + R)/R)
                                                V2 = -(U2/R)
                                                V3 = -(U3/R)
                                                U2 = V2/V1
                                                U3 = V3/V1
                                                for I in range(LOR1, LL + 1):
                                                    T = A_[oA+I+K2*s1A] + U2*A_[oA+I+K1*s1A] + U3*A_[oA+I+K*s1A]
                                                    A_[oA+I+K2*s1A] = A_[oA+I+K2*s1A] + T*V1
                                                    A_[oA+I+K1*s1A] = A_[oA+I+K1*s1A] + T*V2
                                                    A_[oA+I+K*s1A] = A_[oA+I+K*s1A] + T*V3
                                                    T = B_[oB+I+K2*s1B] + U2*B_[oB+I+K1*s1B] + U3*B_[oB+I+K*s1B]
                                                    B_[oB+I+K2*s1B] = B_[oB+I+K2*s1B] + T*V1
                                                    B_[oB+I+K1*s1B] = B_[oB+I+K1*s1B] + T*V2
                                                    B_[oB+I+K*s1B] = B_[oB+I+K*s1B] + T*V3
                                                B_[oB+K2+K*s1B] = 0.0
                                                B_[oB+K2+K1*s1B] = 0.0
                                                if not MATZ:
                                                    _p5 = 240
                                                    continue
                                                for I in range(1, N + 1):
                                                    T = Z_[oZ+I+K2*s1Z] + U2*Z_[oZ+I+K1*s1Z] + U3*Z_[oZ+I+K*s1Z]
                                                    Z_[oZ+I+K2*s1Z] = Z_[oZ+I+K2*s1Z] + T*V1
                                                    Z_[oZ+I+K1*s1Z] = Z_[oZ+I+K1*s1Z] + T*V2
                                                    Z_[oZ+I+K*s1Z] = Z_[oZ+I+K*s1Z] + T*V3
                                            _p5 = 240
                                        if _p5 == 240:
                                            S = abs(B_[oB+K1+K1*s1B]) + abs(B_[oB+K1+K*s1B])
                                            if S != 0.0:
                                                U1 = B_[oB+K1+K1*s1B]/S
                                                U2 = B_[oB+K1+K*s1B]/S
                                                R = _sign(sqrt(U1*U1 + U2*U2), U1)
                                                V1 = -((U1 + R)/R)
                                                V2 = -(U2/R)
                                                U2 = V2/V1
                                                for I in range(LOR1, LL + 1):
                                                    T = A_[oA+I+K1*s1A] + U2*A_[oA+I+K*s1A]
                                                    A_[oA+I+K1*s1A] = A_[oA+I+K1*s1A] + T*V1
                                                    A_[oA+I+K*s1A] = A_[oA+I+K*s1A] + T*V2
                                                    T = B_[oB+I+K1*s1B] + U2*B_[oB+I+K*s1B]
                                                    B_[oB+I+K1*s1B] = B_[oB+I+K1*s1B] + T*V1
                                                    B_[oB+I+K*s1B] = B_[oB+I+K*s1B] + T*V2
                                                B_[oB+K1+K*s1B] = 0.0
                                                if not MATZ:
                                                    _j = 260
                                                    break
                                                for I in range(1, N + 1):
                                                    T = Z_[oZ+I+K1*s1Z] + U2*Z_[oZ+I+K*s1Z]
                                                    Z_[oZ+I+K1*s1Z] = Z_[oZ+I+K1*s1Z] + T*V1
                                                    Z_[oZ+I+K*s1Z] = Z_[oZ+I+K*s1Z] + T*V2
                                        break
                                    if _j in (260,):
                                        _j = 0; continue
                                    if _j: break
                                if _j: break
                                _j = 70
                                break
                            break
                        if _j in (70,):
                            _j = 0; continue
                        if _j: break
                        break
                    if _j in (1000,):
                        _j = 0; continue
                    if _j: break
                    _p1 = 1000
                if _p1 == 1000:
                    IERR_[oIERR] = EN
                break
            if _j:
                _j = 0; continue
        break
    if N > 1:
        B_[oB+N+s1B] = EPSB
    return
