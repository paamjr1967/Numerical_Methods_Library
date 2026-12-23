from .r1mach import r1mach

MACHEP_ = [0.0]
FIRST_ = [True]

def bisect(_N, _EPS1, _D, _E, _E2, _LB, _UB, _MM, _M, _W, _IND, _IERR, _RV4, _RV5):
    """Compute the eigenvalues of a symmetric tridiagonal matrix in a given interval using Sturm sequencing."""
    N = _N[0][_N[1]]
    EPS1_, oEPS1 = _EPS1
    LB_, oLB = _LB
    UB_, oUB = _UB
    MM = _MM[0][_MM[1]]
    M_, oM = _M
    IERR_, oIERR = _IERR
    I = J = K = L = P = Q = R = S = II = M1 = M2 = TAG = 0
    ISTURM = 0
    U = V = T1 = T2 = XU = X0 = X1 = S1 = S2 = 0.0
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
    RV4_, oRV4_ = _RV4
    oRV4 = oRV4_ - 1
    RV5_, oRV5_ = _RV5
    oRV5 = oRV5_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                MACHEP_[0] = r1mach(([4], 0))
            FIRST_[0] = False
            IERR_[oIERR] = 0
            TAG = 0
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
            TAG = TAG + 1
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
                M1 = P
                M2 = P
                RV5_[oRV5+P] = D_[oD+P]
                _p1 = 900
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
            _r4 = range(M1, M2 + 1)
            for I in _r4:
                RV5_[oRV5+I] = UB_[oUB]
                RV4_[oRV4+I] = LB_[oLB]
            else: I = _r4.start + len(_r4)*_r4.step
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
            _r5 = range(P, Q + 1)
            for I in _r5:
                if U == 0.0:
                    V = abs(E_[oE+I])/MACHEP_[0]
                    if E2_[oE2+I] == 0.0:
                        V = 0.0
                else:
                    V = E2_[oE2+I]/U
                U = D_[oD+I] - X1 - V
                if U < 0.0:
                    S = S + 1
            else: I = _r5.start + len(_r5)*_r5.step
            _t6 = ISTURM
            if _t6 == 1:
                _p1 = 60
                continue
            if _t6 == 2:
                _p1 = 80
                continue
            if _t6 == 3:
                _p1 = 200
                continue
            if _t6 == 4:
                _p1 = 220
                continue
            if _t6 == 5:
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
            _p1 = 900
        if _p1 == 900:
            S = R
            R = R + M2 - M1 + 1
            J = 1
            K = M1
            for L in range(1, R + 1):
                _p7 = 0
                while True:
                    if _p7 == 0:
                        if not J > S:
                            if K > M2:
                                _p1 = 940
                                _j = 940
                                break
                            if RV5_[oRV5+K] >= W_[oW+L]:
                                _p7 = 915
                                continue
                            for II in range(J, S + 1):
                                I = L + S - II
                                W_[oW+I+1] = W_[oW+I]
                                IND_[oIND+I+1] = IND_[oIND+I]
                        W_[oW+L] = RV5_[oRV5+K]
                        IND_[oIND+L] = TAG
                        K = K + 1
                        _j = 920
                        break
                    if _p7 == 915:
                        J = J + 1
                    break
                if _j in (920,):
                    _j = 0; continue
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 940
        if _p1 == 940:
            if Q < N:
                _p1 = 100
                continue
            LB_[oLB] = T1
            UB_[oUB] = T2
            return
        break
