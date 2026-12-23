def dpolvl(_NDER, _XX, _YFIT, _YP, _N, _X, _C, _WORK, _IERR):
    """Calculate the value of a polynomial and its first NDER derivatives where the polynomial was produced by a previous call to DPLINT."""
    NDER = _NDER[0][_NDER[1]]
    XX = _XX[0][_XX[1]]
    YFIT_, oYFIT = _YFIT
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = IM1 = IZERO = K = KM1 = KM1PI = KM2PN = KM2PNI = M = MM = NDR = NMKP1 = 0
    NPKM1 = 0
    FAC = PIONE = PITWO = PONE = PTWO = XK = 0.0
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 1
            if not NDER > 0:
                PIONE = 1.0
                PONE = C_[oC+1]
                YFIT_[oYFIT] = PONE
                if N == 1:
                    return
                for K in range(2, N + 1):
                    PITWO = (XX - X_[oX+K-1])*PIONE
                    PIONE = PITWO
                    PTWO = PONE + PITWO*C_[oC+K]
                    PONE = PTWO
                YFIT_[oYFIT] = PTWO
                return
            if not N > 1:
                YFIT_[oYFIT] = C_[oC+1]
                for K in range(1, NDER + 1):
                    YP_[oYP+K] = 0.0
                return
            if not NDER < N:
                IZERO = 1
                NDR = N - 1
            else:
                IZERO = 0
                NDR = NDER
            M = NDR + 1
            MM = M
            for K in range(1, NDR + 1):
                YP_[oYP+K] = C_[oC+K+1]
            WORK_[oWORK+1] = 1.0
            PONE = C_[oC+1]
            for K in range(2, N + 1):
                KM1 = K - 1
                NPKM1 = N + K - 1
                WORK_[oWORK+NPKM1] = XX - X_[oX+KM1]
                WORK_[oWORK+K] = WORK_[oWORK+NPKM1]*WORK_[oWORK+KM1]
                PTWO = PONE + WORK_[oWORK+K]*C_[oC+K]
                PONE = PTWO
            YFIT_[oYFIT] = PTWO
            if N != 2:
                if M == N:
                    MM = NDR
                for K in range(2, MM + 1):
                    NMKP1 = N - K + 1
                    KM1 = K - 1
                    KM2PN = K - 2 + N
                    for I in range(2, NMKP1 + 1):
                        KM2PNI = KM2PN + I
                        IM1 = I - 1
                        KM1PI = KM1 + I
                        WORK_[oWORK+I] = WORK_[oWORK+KM2PNI]*WORK_[oWORK+IM1] + WORK_[oWORK+I]
                        YP_[oYP+KM1] = YP_[oYP+KM1] + WORK_[oWORK+I]*C_[oC+KM1PI]
                if NDR == 1:
                    _p1 = 10110
                    continue
                FAC = 1.0
                for K in range(2, NDR + 1):
                    XK = float(K)
                    FAC = XK*FAC
                    YP_[oYP+K] = FAC*YP_[oYP+K]
            _p1 = 10110
        if _p1 == 10110:
            if IZERO == 0:
                return
            for K in range(N, NDER + 1):
                YP_[oYP+K] = 0.0
            return
        break
