from .._rt import sqrt

def tinvit(_NM, _N, _D, _E, _E2, _M, _W, _IND, _Z, _IERR, _RV1, _RV2, _RV3, _RV4, _RV6):
    """Compute the eigenvectors of symmetric tridiagonal matrix corresponding to specified eigenvalues, using inverse iteration."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    IERR_, oIERR = _IERR
    I = J = P = Q = R = S = II = IP = ITS = TAG = GROUP = 0
    U = V = UK = XU = X0 = X1 = EPS2 = EPS3 = EPS4 = NORM = ORDER = 0.0
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    RV1_, oRV1_ = _RV1
    oRV1 = oRV1_ - 1
    RV2_, oRV2_ = _RV2
    oRV2 = oRV2_ - 1
    RV3_, oRV3_ = _RV3
    oRV3 = oRV3_ - 1
    RV4_, oRV4_ = _RV4
    oRV4 = oRV4_ - 1
    RV6_, oRV6_ = _RV6
    oRV6 = oRV6_ - 1
    _j = 0
    IERR_[oIERR] = 0
    if M == 0:
        return
    TAG = 0
    ORDER = 1.0 - E2_[oE2+1]
    Q = 0
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                P = Q + 1
                _r2 = range(P, N + 1)
                for Q in _r2:
                    if Q == N:
                        _p1 = 140
                        _j = 140
                        break
                    if E2_[oE2+Q+1] == 0.0:
                        _p1 = 140
                        _j = 140
                        break
                else: Q = _r2.start + len(_r2)*_r2.step
                if _j:
                    _j = 0; continue
                _p1 = 140
            if _p1 == 140:
                TAG = TAG + 1
                S = 0
                for R in range(1, M + 1):
                    if IND_[oIND+R] == TAG:
                        _p3 = 0
                        while True:
                            if _p3 == 0:
                                ITS = 1
                                X1 = W_[oW+R]
                                if S != 0:
                                    _p3 = 510
                                    continue
                                XU = 1.0
                                if P == Q:
                                    RV6_[oRV6+P] = 1.0
                                    _p3 = 870
                                    continue
                                NORM = abs(D_[oD+P])
                                IP = P + 1
                                _r4 = range(IP, Q + 1)
                                for I in _r4:
                                    NORM = max(NORM, abs(D_[oD+I]) + abs(E_[oE+I]))
                                else: I = _r4.start + len(_r4)*_r4.step
                                EPS2 = 0.001*NORM
                                EPS3 = NORM
                                while True:
                                    EPS3 = 0.5*EPS3
                                    if NORM + EPS3 > NORM:
                                        continue
                                    break
                                UK = sqrt(float(Q - P + 5))
                                EPS3 = UK*EPS3
                                EPS4 = UK*EPS3
                                UK = EPS4/UK
                                S = P
                                _p3 = 505
                            if _p3 == 505:
                                GROUP = 0
                                _p3 = 520
                                continue
                            if _p3 == 510:
                                if abs(X1 - X0) >= EPS2:
                                    _p3 = 505
                                    continue
                                GROUP = GROUP + 1
                                if ORDER*(X1 - X0) <= 0.0:
                                    X1 = X0 + ORDER*EPS3
                                _p3 = 520
                            if _p3 == 520:
                                V = 0.0
                                _r5 = range(P, Q + 1)
                                for I in _r5:
                                    RV6_[oRV6+I] = UK
                                    if I != P:
                                        if not abs(E_[oE+I]) < abs(U):
                                            XU = U/E_[oE+I]
                                            RV4_[oRV4+I] = XU
                                            RV1_[oRV1+I-1] = E_[oE+I]
                                            RV2_[oRV2+I-1] = D_[oD+I] - X1
                                            RV3_[oRV3+I-1] = 0.0
                                            if I != Q:
                                                RV3_[oRV3+I-1] = E_[oE+I+1]
                                            U = V - XU*RV2_[oRV2+I-1]
                                            V = -(XU*RV3_[oRV3+I-1])
                                            continue
                                        XU = E_[oE+I]/U
                                        RV4_[oRV4+I] = XU
                                        RV1_[oRV1+I-1] = U
                                        RV2_[oRV2+I-1] = V
                                        RV3_[oRV3+I-1] = 0.0
                                    U = D_[oD+I] - X1 - XU*V
                                    if I != Q:
                                        V = E_[oE+I+1]
                                else: I = _r5.start + len(_r5)*_r5.step
                                if U == 0.0:
                                    U = EPS3
                                RV1_[oRV1+Q] = U
                                RV2_[oRV2+Q] = 0.0
                                RV3_[oRV3+Q] = 0.0
                                while True:
                                    for II in range(P, Q + 1):
                                        I = P + Q - II
                                        RV6_[oRV6+I] = (RV6_[oRV6+I] - U*RV2_[oRV2+I] - V*RV3_[oRV3+I])/RV1_[oRV1+I]
                                        V = U
                                        U = RV6_[oRV6+I]
                                    if GROUP != 0:
                                        J = R
                                        for JJ in range(1, GROUP + 1):
                                            while True:
                                                J = J - 1
                                                if IND_[oIND+J] != TAG:
                                                    continue
                                                break
                                            XU = 0.0
                                            _r6 = range(P, Q + 1)
                                            for I in _r6:
                                                XU = XU + RV6_[oRV6+I]*Z_[oZ+I+J*s1Z]
                                            else: I = _r6.start + len(_r6)*_r6.step
                                            _r7 = range(P, Q + 1)
                                            for I in _r7:
                                                RV6_[oRV6+I] = RV6_[oRV6+I] - XU*Z_[oZ+I+J*s1Z]
                                            else: I = _r7.start + len(_r7)*_r7.step
                                    NORM = 0.0
                                    _r8 = range(P, Q + 1)
                                    for I in _r8:
                                        NORM = NORM + abs(RV6_[oRV6+I])
                                    else: I = _r8.start + len(_r8)*_r8.step
                                    if not NORM >= 1.0:
                                        if ITS != 5:
                                            if NORM == 0.0:
                                                RV6_[oRV6+S] = EPS4
                                                S = S + 1
                                                if S > Q:
                                                    S = P
                                            else:
                                                XU = EPS4/NORM
                                                _r9 = range(P, Q + 1)
                                                for I in _r9:
                                                    RV6_[oRV6+I] = RV6_[oRV6+I]*XU
                                                else: I = _r9.start + len(_r9)*_r9.step
                                            _r10 = range(IP, Q + 1)
                                            for I in _r10:
                                                U = RV6_[oRV6+I]
                                                if RV1_[oRV1+I-1] == E_[oE+I]:
                                                    U = RV6_[oRV6+I-1]
                                                    RV6_[oRV6+I-1] = RV6_[oRV6+I]
                                                RV6_[oRV6+I] = U - RV4_[oRV4+I]*RV6_[oRV6+I-1]
                                            else: I = _r10.start + len(_r10)*_r10.step
                                            ITS = ITS + 1
                                            continue
                                        IERR_[oIERR] = -R
                                        XU = 0.0
                                    else:
                                        U = 0.0
                                        _r11 = range(P, Q + 1)
                                        for I in _r11:
                                            U = U + RV6_[oRV6+I]**2
                                        else: I = _r11.start + len(_r11)*_r11.step
                                        XU = 1.0/sqrt(U)
                                    break
                                _p3 = 870
                            if _p3 == 870:
                                _r12 = range(1, N + 1)
                                for I in _r12:
                                    Z_[oZ+I+R*s1Z] = 0.0
                                else: I = _r12.start + len(_r12)*_r12.step
                                _r13 = range(P, Q + 1)
                                for I in _r13:
                                    Z_[oZ+I+R*s1Z] = RV6_[oRV6+I]*XU
                                else: I = _r13.start + len(_r13)*_r13.step
                                X0 = X1
                            break
                if Q < N:
                    _j = 100
                    break
            break
        if _j:
            _j = 0; continue
        break
    return
