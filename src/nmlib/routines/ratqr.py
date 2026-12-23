from .r1mach import r1mach

MACHEP_ = [0.0]
FIRST_ = [True]

def ratqr(_N, _EPS1, _D, _E, _E2, _M, _W, _IND, _BD, _TYPE, _IDEF, _IERR):
    """Compute the largest or smallest eigenvalues of a symmetric tridiagonal matrix using the rational QR method with Newton correction."""
    N = _N[0][_N[1]]
    EPS1_, oEPS1 = _EPS1
    M = _M[0][_M[1]]
    TYPE = _TYPE[0][_TYPE[1]]
    IDEF = _IDEF[0][_IDEF[1]]
    IERR_, oIERR = _IERR
    I = J = K = II = JJ = K1 = JDEF = 0
    F = P = Q = R = S = EP = QP = ERR = TOT = DELTA = 0.0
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
    BD_, oBD_ = _BD
    oBD = oBD_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                MACHEP_[0] = r1mach(([4], 0))
            FIRST_[0] = False
            IERR_[oIERR] = 0
            JDEF = IDEF
            _r2 = range(1, N + 1)
            for I in _r2:
                W_[oW+I] = D_[oD+I]
            else: I = _r2.start + len(_r2)*_r2.step
            if not TYPE:
                J = 1
                _p1 = 400
                continue
            _p1 = 40
        if _p1 == 40:
            ERR = 0.0
            S = 0.0
            TOT = W_[oW+1]
            Q = 0.0
            J = 0
            _r3 = range(1, N + 1)
            for I in _r3:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        P = Q
                        if I != 1:
                            if P > MACHEP_[0]*(abs(D_[oD+I]) + abs(D_[oD+I-1])):
                                _p4 = 80
                                continue
                        E2_[oE2+I] = 0.0
                        _p4 = 80
                    if _p4 == 80:
                        BD_[oBD+I] = E2_[oE2+I]
                        if E2_[oE2+I] == 0.0:
                            J = J + 1
                        IND_[oIND+I] = J
                        Q = 0.0
                        if I != N:
                            Q = abs(E_[oE+I+1])
                        TOT = min(W_[oW+I] - P - Q, TOT)
                    break
            else: I = _r3.start + len(_r3)*_r3.step
            if not (JDEF == 1 and TOT < 0.0):
                _r5 = range(1, N + 1)
                for I in _r5:
                    W_[oW+I] = W_[oW+I] - TOT
                else: I = _r5.start + len(_r5)*_r5.step
            else:
                TOT = 0.0
            for K in range(1, M + 1):
                _p6 = 0
                while True:
                    if _p6 == 0:
                        while True:
                            TOT = TOT + S
                            DELTA = W_[oW+N] - S
                            I = N
                            F = abs(MACHEP_[0]*TOT)
                            if EPS1_[oEPS1] < F:
                                EPS1_[oEPS1] = F
                            if not DELTA > EPS1_[oEPS1]:
                                if DELTA < -EPS1_[oEPS1]:
                                    _p1 = 1000
                                    _j = 1000
                                    break
                            else:
                                if K != N:
                                    K1 = K + 1
                                    _r7 = range(K1, N + 1)
                                    for J in _r7:
                                        if BD_[oBD+J] <= (MACHEP_[0]*(W_[oW+J] + W_[oW+J-1]))**2:
                                            BD_[oBD+J] = 0.0
                                    else: J = _r7.start + len(_r7)*_r7.step
                                F = BD_[oBD+N]/DELTA
                                QP = DELTA + F
                                P = 1.0
                                if K != N:
                                    K1 = N - K
                                    _r8 = range(1, K1 + 1)
                                    for II in _r8:
                                        I = N - II
                                        Q = W_[oW+I] - S - F
                                        R = Q/QP
                                        P = P*R + 1.0
                                        EP = F*R
                                        W_[oW+I+1] = QP + EP
                                        DELTA = Q - EP
                                        if not DELTA > EPS1_[oEPS1]:
                                            if DELTA < -EPS1_[oEPS1]:
                                                _p1 = 1000
                                                _j = 1000
                                                break
                                            _p6 = 300
                                            _j = 300
                                            break
                                        F = BD_[oBD+I]/Q
                                        QP = DELTA + F
                                        BD_[oBD+I+1] = QP*EP
                                    else: II = _r8.start + len(_r8)*_r8.step
                                    if _j: break
                                W_[oW+K] = QP
                                S = QP/P
                                if TOT + S > TOT:
                                    continue
                                IERR_[oIERR] = 5*N + K
                                S = 0.0
                                DELTA = QP
                                _r9 = range(K, N + 1)
                                for J in _r9:
                                    if not W_[oW+J] > DELTA:
                                        I = J
                                        DELTA = W_[oW+J]
                                else: J = _r9.start + len(_r9)*_r9.step
                            break
                        if _j in (300,):
                            _j = 0; continue
                        if _j: break
                        _p6 = 300
                    if _p6 == 300:
                        if I < N:
                            BD_[oBD+I+1] = BD_[oBD+I]*F/QP
                        II = IND_[oIND+I]
                        if I != K:
                            K1 = I - K
                            for JJ in range(1, K1 + 1):
                                J = I - JJ
                                W_[oW+J+1] = W_[oW+J] - S
                                BD_[oBD+J+1] = BD_[oBD+J]
                                IND_[oIND+J+1] = IND_[oIND+J]
                        W_[oW+K] = TOT
                        ERR = ERR + abs(DELTA)
                        BD_[oBD+K] = ERR
                        IND_[oIND+K] = II
                    break
                if _j: break
            if _j:
                _j = 0; continue
            if TYPE:
                _p1 = 1001
                continue
            F = BD_[oBD+1]
            E2_[oE2+1] = 2.0
            BD_[oBD+1] = F
            J = 2
            _p1 = 400
        if _p1 == 400:
            _r10 = range(1, N + 1)
            for I in _r10:
                W_[oW+I] = -W_[oW+I]
            else: I = _r10.start + len(_r10)*_r10.step
            JDEF = -JDEF
            _t11 = J
            if _t11 == 1:
                _p1 = 40
                continue
            if _t11 == 2:
                _p1 = 1001
                continue
            _p1 = 1000
        if _p1 == 1000:
            IERR_[oIERR] = 6*N + 1
            _p1 = 1001
        if _p1 == 1001:
            return
        break
