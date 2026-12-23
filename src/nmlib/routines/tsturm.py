from .._rt import sqrt
from .r1mach import r1mach

MACHEP_ = [0.0]
FIRST_ = [True]

def tsturm(_NM, _N, _EPS1, _D, _E, _E2, _LB, _UB, _MM, _M, _W, _Z, _IERR, _RV1, _RV2, _RV3, _RV4, _RV5, _RV6):
    """Find those eigenvalues of a symmetric tridiagonal matrix in a given interval and their associated eigenvectors by Sturm sequencing."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    EPS1_, oEPS1 = _EPS1
    LB_, oLB = _LB
    UB_, oUB = _UB
    MM = _MM[0][_MM[1]]
    M_, oM = _M
    IERR_, oIERR = _IERR
    I = J = K = P = Q = R = S = II = IP = JJ = M1 = M2 = 0
    ITS = GROUP = ISTURM = 0
    U = V = T1 = T2 = UK = XU = X0 = X1 = EPS2 = EPS3 = EPS4 = NORM = 0.0
    S1 = S2 = 0.0
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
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
    RV5_, oRV5_ = _RV5
    oRV5 = oRV5_ - 1
    RV6_, oRV6_ = _RV6
    oRV6 = oRV6_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                MACHEP_[0] = r1mach(([4], 0))
            FIRST_[0] = False
            IERR_[oIERR] = 0
            T1 = LB_[oLB]
            T2 = UB_[oUB]
            _r2 = range(1, N + 1)
            for I in _r2:
                if I != 1:
                    S1 = abs(D_[oD+I]) + abs(D_[oD+I-1])
                    S2 = S1 + abs(E_[oE+I])
                    if S2 > S1:
                        continue
                E2_[oE2+I] = 0.0
            else: I = _r2.start + len(_r2)*_r2.step
            P = 1
            Q = N
            X1 = UB_[oUB]
            ISTURM = 1
            _p1 = 320
            continue
        if _p1 == 60:
            M_[oM] = S
            X1 = LB_[oLB]
            ISTURM = 2
            _p1 = 320
            continue
        if _p1 == 80:
            M_[oM] = M_[oM] - S
            if M_[oM] > MM:
                IERR_[oIERR] = 3*N + 1
                LB_[oLB] = T1
                UB_[oUB] = T2
                return
            Q = 0
            R = 0
            _p1 = 100
        if _p1 == 100:
            if R == M_[oM]:
                LB_[oLB] = T1
                UB_[oUB] = T2
                return
            P = Q + 1
            XU = D_[oD+P]
            X0 = D_[oD+P]
            U = 0.0
            _r3 = range(P, N + 1)
            for Q in _r3:
                X1 = U
                U = 0.0
                V = 0.0
                if Q != N:
                    U = abs(E_[oE+Q+1])
                    V = E2_[oE2+Q+1]
                XU = min(D_[oD+Q] - (X1 + U), XU)
                X0 = max(D_[oD+Q] + (X1 + U), X0)
                if V == 0.0:
                    _p1 = 140
                    _j = 140
                    break
            else: Q = _r3.start + len(_r3)*_r3.step
            if _j:
                _j = 0; continue
            _p1 = 140
        if _p1 == 140:
            X1 = max(abs(XU), abs(X0))*MACHEP_[0]
            if EPS1_[oEPS1] <= 0.0:
                EPS1_[oEPS1] = -X1
            if P == Q:
                if T1 > D_[oD+P] or D_[oD+P] >= T2:
                    _p1 = 940
                    continue
                R = R + 1
                _r4 = range(1, N + 1)
                for I in _r4:
                    Z_[oZ+I+R*s1Z] = 0.0
                else: I = _r4.start + len(_r4)*_r4.step
                W_[oW+R] = D_[oD+P]
                Z_[oZ+P+R*s1Z] = 1.0
                _p1 = 940
                continue
            X1 = X1*(Q - P + 1)
            LB_[oLB] = max(T1, XU - X1)
            UB_[oUB] = min(T2, X0 + X1)
            X1 = LB_[oLB]
            ISTURM = 3
            _p1 = 320
            continue
        if _p1 == 200:
            M1 = S + 1
            X1 = UB_[oUB]
            ISTURM = 4
            _p1 = 320
            continue
        if _p1 == 220:
            M2 = S
            if M1 > M2:
                _p1 = 940
                continue
            X0 = UB_[oUB]
            ISTURM = 5
            _r5 = range(M1, M2 + 1)
            for I in _r5:
                RV5_[oRV5+I] = UB_[oUB]
                RV4_[oRV4+I] = LB_[oLB]
            else: I = _r5.start + len(_r5)*_r5.step
            K = M2
            _p1 = 250
        if _p1 == 250:
            XU = LB_[oLB]
            for II in range(M1, K + 1):
                I = M1 + K - II
                if not XU >= RV4_[oRV4+I]:
                    XU = RV4_[oRV4+I]
                    _p1 = 280
                    _j = 280
                    break
            if _j:
                _j = 0; continue
            _p1 = 280
        if _p1 == 280:
            if X0 > RV5_[oRV5+K]:
                X0 = RV5_[oRV5+K]
            _p1 = 300
        if _p1 == 300:
            X1 = (XU + X0)*0.5
            S1 = 2.0*(abs(XU) + abs(X0) + abs(EPS1_[oEPS1]))
            S2 = S1 + abs(X0 - XU)
            if S2 == S1:
                _p1 = 420
                continue
            _p1 = 320
        if _p1 == 320:
            S = P - 1
            U = 1.0
            _r6 = range(P, Q + 1)
            for I in _r6:
                if U == 0.0:
                    V = abs(E_[oE+I])/MACHEP_[0]
                    if E2_[oE2+I] == 0.0:
                        V = 0.0
                else:
                    V = E2_[oE2+I]/U
                U = D_[oD+I] - X1 - V
                if U < 0.0:
                    S = S + 1
            else: I = _r6.start + len(_r6)*_r6.step
            _t7 = ISTURM
            if _t7 == 1:
                _p1 = 60
                continue
            if _t7 == 2:
                _p1 = 80
                continue
            if _t7 == 3:
                _p1 = 200
                continue
            if _t7 == 4:
                _p1 = 220
                continue
            if _t7 == 5:
                _p1 = 360
                continue
            _p1 = 360
        if _p1 == 360:
            if not S >= K:
                XU = X1
                if not S >= M1:
                    RV4_[oRV4+M1] = X1
                    _p1 = 300
                    continue
                RV4_[oRV4+S+1] = X1
                if RV5_[oRV5+S] > X1:
                    RV5_[oRV5+S] = X1
                _p1 = 300
                continue
            X0 = X1
            _p1 = 300
            continue
        if _p1 == 420:
            RV5_[oRV5+K] = X1
            K = K - 1
            if K >= M1:
                _p1 = 250
                continue
            NORM = abs(D_[oD+P])
            IP = P + 1
            _r8 = range(IP, Q + 1)
            for I in _r8:
                NORM = max(NORM, abs(D_[oD+I]) + abs(E_[oE+I]))
            else: I = _r8.start + len(_r8)*_r8.step
            EPS2 = 0.001*NORM
            UK = sqrt(float(Q - P + 5))
            EPS3 = UK*MACHEP_[0]*NORM
            EPS4 = UK*EPS3
            UK = EPS4/sqrt(UK)
            GROUP = 0
            S = P
            _r9 = range(M1, M2 + 1)
            for K in _r9:
                R = R + 1
                ITS = 1
                W_[oW+R] = RV5_[oRV5+K]
                X1 = RV5_[oRV5+K]
                if K != M1:
                    if X1 - X0 >= EPS2:
                        GROUP = -1
                    GROUP = GROUP + 1
                    if X1 <= X0:
                        X1 = X0 + EPS3
                V = 0.0
                _r10 = range(P, Q + 1)
                for I in _r10:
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
                else: I = _r10.start + len(_r10)*_r10.step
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
                        for JJ in range(1, GROUP + 1):
                            J = R - GROUP - 1 + JJ
                            XU = 0.0
                            _r11 = range(P, Q + 1)
                            for I in _r11:
                                XU = XU + RV6_[oRV6+I]*Z_[oZ+I+J*s1Z]
                            else: I = _r11.start + len(_r11)*_r11.step
                            _r12 = range(P, Q + 1)
                            for I in _r12:
                                RV6_[oRV6+I] = RV6_[oRV6+I] - XU*Z_[oZ+I+J*s1Z]
                            else: I = _r12.start + len(_r12)*_r12.step
                    NORM = 0.0
                    _r13 = range(P, Q + 1)
                    for I in _r13:
                        NORM = NORM + abs(RV6_[oRV6+I])
                    else: I = _r13.start + len(_r13)*_r13.step
                    if not NORM >= 1.0:
                        if ITS == 5:
                            IERR_[oIERR] = 4*N + R
                            LB_[oLB] = T1
                            UB_[oUB] = T2
                            return
                        if NORM == 0.0:
                            RV6_[oRV6+S] = EPS4
                            S = S + 1
                            if S > Q:
                                S = P
                        else:
                            XU = EPS4/NORM
                            _r14 = range(P, Q + 1)
                            for I in _r14:
                                RV6_[oRV6+I] = RV6_[oRV6+I]*XU
                            else: I = _r14.start + len(_r14)*_r14.step
                        _r15 = range(IP, Q + 1)
                        for I in _r15:
                            U = RV6_[oRV6+I]
                            if RV1_[oRV1+I-1] == E_[oE+I]:
                                U = RV6_[oRV6+I-1]
                                RV6_[oRV6+I-1] = RV6_[oRV6+I]
                            RV6_[oRV6+I] = U - RV4_[oRV4+I]*RV6_[oRV6+I-1]
                        else: I = _r15.start + len(_r15)*_r15.step
                        ITS = ITS + 1
                        continue
                    break
                U = 0.0
                _r16 = range(P, Q + 1)
                for I in _r16:
                    U = U + RV6_[oRV6+I]**2
                else: I = _r16.start + len(_r16)*_r16.step
                XU = 1.0/sqrt(U)
                _r17 = range(1, N + 1)
                for I in _r17:
                    Z_[oZ+I+R*s1Z] = 0.0
                else: I = _r17.start + len(_r17)*_r17.step
                _r18 = range(P, Q + 1)
                for I in _r18:
                    Z_[oZ+I+R*s1Z] = RV6_[oRV6+I]*XU
                else: I = _r18.start + len(_r18)*_r18.step
                X0 = X1
            else: K = _r9.start + len(_r9)*_r9.step
            _p1 = 940
        if _p1 == 940:
            if Q < N:
                _p1 = 100
                continue
            LB_[oLB] = T1
            UB_[oUB] = T2
            return
        break
