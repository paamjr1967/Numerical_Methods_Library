from .._rt import _drange, _imod, sqrt

def bandr(_NM, _N, _MB, _A, _D, _E, _E2, _MATZ, _Z):
    """Reduce a real symmetric band matrix to symmetric tridiagonal matrix and, optionally, accumulate orthogonal similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MB = _MB[0][_MB[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    J = K = L = R = I1 = I2 = J1 = J2 = KR = MR = M1 = N2 = 0
    R1 = UGL = MAXL = MAXR = 0
    G = U = B1 = B2 = C2 = F1 = F2 = S2 = DMIN = DMINRT = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            DMIN = 5.421010862427522e-20
            DMINRT = 2.3283064365386963e-10
            for J in range(1, N + 1):
                D_[oD+J] = 1.0
            if MATZ:
                for J in range(1, N + 1):
                    for K in range(1, N + 1):
                        Z_[oZ+J+K*s1Z] = 0.0
                    Z_[oZ+J+J*s1Z] = 1.0
            M1 = MB - 1
            _t2 = M1 - 1
            if _t2 < 0:
                _p1 = 900
                continue
            if _t2 == 0:
                _p1 = 800
                continue
            _p1 = 70
            continue
        if _p1 == 70:
            N2 = N - 2
            for K in range(1, N2 + 1):
                MAXR = min(M1, N - K)
                for R1 in range(2, MAXR + 1):
                    R = MAXR + 2 - R1
                    KR = K + R
                    MR = MB - R
                    G = A_[oA+KR+MR*s1A]
                    A_[oA+KR+s1A-1] = A_[oA+KR+(MR + 1)*s1A-1]
                    UGL = K
                    for J in _drange(KR, N, M1):
                        J1 = J - 1
                        J2 = J1 - 1
                        if G == 0.0:
                            _j = 600
                            break
                        B1 = A_[oA+J1+s1A]/G
                        B2 = B1*D_[oD+J1]/D_[oD+J]
                        S2 = 1.0/(1.0 + B1*B2)
                        if not S2 >= 0.5:
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    B1 = G/A_[oA+J1+s1A]
                                    B2 = B1*D_[oD+J]/D_[oD+J1]
                                    C2 = 1.0 - S2
                                    D_[oD+J1] = C2*D_[oD+J1]
                                    D_[oD+J] = C2*D_[oD+J]
                                    F1 = 2.0*A_[oA+J+M1*s1A]
                                    F2 = B1*A_[oA+J1+MB*s1A]
                                    A_[oA+J+M1*s1A] = -(B2*(B1*A_[oA+J+M1*s1A] - A_[oA+J+MB*s1A])) - F2 + A_[oA+J+M1*s1A]
                                    A_[oA+J1+MB*s1A] = B2*(B2*A_[oA+J+MB*s1A] + F1) + A_[oA+J1+MB*s1A]
                                    A_[oA+J+MB*s1A] = B1*(F2 - F1) + A_[oA+J+MB*s1A]
                                    for L in range(UGL, J2 + 1):
                                        I2 = MB - J + L
                                        U = A_[oA+J1+(I2 + 1)*s1A] + B2*A_[oA+J+I2*s1A]
                                        A_[oA+J+I2*s1A] = -(B1*A_[oA+J1+(I2 + 1)*s1A]) + A_[oA+J+I2*s1A]
                                        A_[oA+J1+(I2 + 1)*s1A] = U
                                    UGL = J
                                    A_[oA+J1+s1A] = A_[oA+J1+s1A] + B2*G
                                    if J != N:
                                        MAXL = min(M1, N - J1)
                                        for L in range(2, MAXL + 1):
                                            I1 = J1 + L
                                            I2 = MB - L
                                            U = A_[oA+I1+I2*s1A] + B2*A_[oA+I1+(I2 + 1)*s1A]
                                            A_[oA+I1+(I2 + 1)*s1A] = -(B1*A_[oA+I1+I2*s1A]) + A_[oA+I1+(I2 + 1)*s1A]
                                            A_[oA+I1+I2*s1A] = U
                                        I1 = J + M1
                                        if I1 > N:
                                            _p3 = 350
                                            continue
                                        G = B2*A_[oA+I1+s1A]
                                    _p3 = 350
                                if _p3 == 350:
                                    if not MATZ:
                                        _j = 500
                                        break
                                    for L in range(1, N + 1):
                                        U = Z_[oZ+L+J1*s1Z] + B2*Z_[oZ+L+J*s1Z]
                                        Z_[oZ+L+J*s1Z] = -(B1*Z_[oZ+L+J1*s1Z]) + Z_[oZ+L+J*s1Z]
                                        Z_[oZ+L+J1*s1Z] = U
                                break
                            if _j:
                                _j = 0; continue
                        else:
                            _p4 = 0
                            while True:
                                if _p4 == 0:
                                    U = D_[oD+J1]
                                    D_[oD+J1] = S2*D_[oD+J]
                                    D_[oD+J] = S2*U
                                    F1 = 2.0*A_[oA+J+M1*s1A]
                                    F2 = B1*A_[oA+J+MB*s1A]
                                    U = B1*(F2 - F1) + A_[oA+J1+MB*s1A]
                                    A_[oA+J+M1*s1A] = B2*(B1*A_[oA+J+M1*s1A] - A_[oA+J1+MB*s1A]) + F2 - A_[oA+J+M1*s1A]
                                    A_[oA+J1+MB*s1A] = B2*(B2*A_[oA+J1+MB*s1A] + F1) + A_[oA+J+MB*s1A]
                                    A_[oA+J+MB*s1A] = U
                                    for L in range(UGL, J2 + 1):
                                        I2 = MB - J + L
                                        U = B2*A_[oA+J1+(I2 + 1)*s1A] + A_[oA+J+I2*s1A]
                                        A_[oA+J+I2*s1A] = -A_[oA+J1+(I2 + 1)*s1A] + B1*A_[oA+J+I2*s1A]
                                        A_[oA+J1+(I2 + 1)*s1A] = U
                                    UGL = J
                                    A_[oA+J1+s1A] = B2*A_[oA+J1+s1A] + G
                                    if J != N:
                                        MAXL = min(M1, N - J1)
                                        for L in range(2, MAXL + 1):
                                            I1 = J1 + L
                                            I2 = MB - L
                                            U = B2*A_[oA+I1+I2*s1A] + A_[oA+I1+(I2 + 1)*s1A]
                                            A_[oA+I1+(I2 + 1)*s1A] = -A_[oA+I1+I2*s1A] + B1*A_[oA+I1+(I2 + 1)*s1A]
                                            A_[oA+I1+I2*s1A] = U
                                        I1 = J + M1
                                        if I1 > N:
                                            _p4 = 480
                                            continue
                                        G = A_[oA+I1+s1A]
                                        A_[oA+I1+s1A] = B1*A_[oA+I1+s1A]
                                    _p4 = 480
                                if _p4 == 480:
                                    if not MATZ:
                                        _j = 500
                                        break
                                    for L in range(1, N + 1):
                                        U = B2*Z_[oZ+L+J1*s1Z] + Z_[oZ+L+J*s1Z]
                                        Z_[oZ+L+J*s1Z] = -Z_[oZ+L+J1*s1Z] + B1*Z_[oZ+L+J*s1Z]
                                        Z_[oZ+L+J1*s1Z] = U
                                break
                            if _j:
                                _j = 0; continue
                    if _j:
                        _j = 0; continue
                if _imod(K, 64) == 0:
                    for J in range(K, N + 1):
                        if not D_[oD+J] >= DMIN:
                            MAXL = max(1, MB + 1 - J)
                            for L in range(MAXL, M1 + 1):
                                A_[oA+J+L*s1A] = DMINRT*A_[oA+J+L*s1A]
                            if J != N:
                                MAXL = min(M1, N - J)
                                for L in range(1, MAXL + 1):
                                    I1 = J + L
                                    I2 = MB - L
                                    A_[oA+I1+I2*s1A] = DMINRT*A_[oA+I1+I2*s1A]
                            if MATZ:
                                for L in range(1, N + 1):
                                    Z_[oZ+L+J*s1Z] = DMINRT*Z_[oZ+L+J*s1Z]
                            A_[oA+J+MB*s1A] = DMIN*A_[oA+J+MB*s1A]
                            D_[oD+J] = D_[oD+J]/DMIN
            _p1 = 800
        if _p1 == 800:
            for J in range(2, N + 1):
                E_[oE+J] = sqrt(D_[oD+J])
            if MATZ:
                for J in range(1, N + 1):
                    for K in range(2, N + 1):
                        Z_[oZ+J+K*s1Z] = E_[oE+K]*Z_[oZ+J+K*s1Z]
            U = 1.0
            for J in range(2, N + 1):
                A_[oA+J+M1*s1A] = U*E_[oE+J]*A_[oA+J+M1*s1A]
                U = E_[oE+J]
                E2_[oE2+J] = A_[oA+J+M1*s1A]**2
                A_[oA+J+MB*s1A] = D_[oD+J]*A_[oA+J+MB*s1A]
                D_[oD+J] = A_[oA+J+MB*s1A]
                E_[oE+J] = A_[oA+J+M1*s1A]
            D_[oD+1] = A_[oA+MB*s1A+1]
            E_[oE+1] = 0.0
            E2_[oE2+1] = 0.0
            return
        if _p1 == 900:
            for J in range(1, N + 1):
                D_[oD+J] = A_[oA+J+MB*s1A]
                E_[oE+J] = 0.0
                E2_[oE2+J] = 0.0
            return
        break
