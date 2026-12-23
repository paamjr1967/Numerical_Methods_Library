from .._rt import _pow, exp, log
from .i1mach import i1mach
from .r1mach import r1mach

NMAX = 100
B = [1.0, -0.5, 0.16666666666666666, -0.03333333333333333, 0.023809523809523808, -0.03333333333333333, 
    0.07575757575757576, -0.2531135531135531, 1.1666666666666667, -7.092156862745098, 54.971177944862156, 
    -529.1242424242424, 6192.123188405797, -86580.25311355312, 1425517.1666666667, -27298231.067816094, 
    601580873.9006424, -15116315767.092157, 429614643061.1667, -13711655205088.332, 488332318973593.2, 
    -1.9296579341940068e+16]

def psifn(_X, _N, _KODE, _M, _ANS, _NZ, _IERR):
    """Compute derivatives of the Psi function."""
    X = _X[0][_X[1]]
    N = _N[0][_N[1]]
    KODE = _KODE[0][_KODE[1]]
    M = _M[0][_M[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    I = J = K = MM = MX = NN = NP = NX = 0
    ARG = DEN = ELIM = EPS = FLN = FN = FNP = FNS = FX = RLN = RXSQ = R1M4 = 0.0
    R1M5 = S = SLOPE = T = TA = TK = TOL = TOLS = TSS = TST = TT = T1 = 0.0
    T2 = WDTOL = XDMLN = XDMY = XINC = XLN = XM = XMIN = XQ = YINT = 0.0
    ANS_, oANS_ = _ANS
    oANS = oANS_ - 1
    TRM = [0.0]*22
    TRMR = [0.0]*100
    _j = 0
    IERR_[oIERR] = 0
    NZ_[oNZ] = 0
    if X <= 0.0:
        IERR_[oIERR] = 1
    if N < 0:
        IERR_[oIERR] = 1
    if KODE < 1 or KODE > 2:
        IERR_[oIERR] = 1
    if M < 1:
        IERR_[oIERR] = 1
    if IERR_[oIERR] != 0:
        return
    MM = M
    NX = min(-i1mach(([12], 0)), i1mach(([13], 0)))
    R1M5 = r1mach(([5], 0))
    R1M4 = r1mach(([4], 0))*0.5
    WDTOL = max(R1M4, 5e-19)
    ELIM = 2.302*(NX*R1M5 - 3.0)
    XLN = log(X)
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                NN = N + MM - 1
                FN = float(NN)
                FNP = FN + 1.0
                T = FNP*XLN
                if not abs(T) > ELIM:
                    if not X < WDTOL:
                        _p2 = 0
                        while True:
                            if _p2 == 0:
                                RLN = R1M5*i1mach(([11], 0))
                                RLN = min(RLN, 18.06)
                                FLN = max(RLN, 3.0) - 3.0
                                YINT = 3.5 + 0.4*FLN
                                SLOPE = 0.21 + FLN*(0.0006038*FLN + 0.008677)
                                XM = YINT + SLOPE*FN
                                MX = int(XM) + 1
                                XMIN = float(MX)
                                if N != 0:
                                    XM = -(2.302*RLN) - min(0.0, XLN)
                                    FNS = float(N)
                                    ARG = XM/FNS
                                    ARG = min(0.0, ARG)
                                    EPS = exp(ARG)
                                    XM = 1.0 - EPS
                                    if abs(ARG) < 0.001:
                                        XM = -ARG
                                    FLN = X*XM/EPS
                                    XM = XMIN - X
                                    if XM > 7.0 and FLN < 15.0:
                                        _p2 = 200
                                        continue
                                XDMY = X
                                XDMLN = XLN
                                XINC = 0.0
                                if not X >= XMIN:
                                    NX = int(X)
                                    XINC = XMIN - NX
                                    XDMY = X + XINC
                                    XDMLN = log(XDMY)
                                T = FN*XDMLN
                                T1 = XDMLN + XDMLN
                                T2 = T + XDMLN
                                TK = max(abs(T), abs(T1), abs(T2))
                                if TK > ELIM:
                                    _p1 = 380
                                    _j = 380
                                    break
                                TSS = exp(-T)
                                TT = 0.5/XDMY
                                T1 = TT
                                TST = WDTOL*TT
                                if NN != 0:
                                    T1 = TT + 1.0/FN
                                RXSQ = 1.0/(XDMY*XDMY)
                                TA = 0.5*RXSQ
                                T = FNP*TA
                                S = T*B[2]
                                if not abs(S) < TST:
                                    TK = 2.0
                                    _r3 = range(4, 23)
                                    for K in _r3:
                                        T = T*((TK + FN + 1.0)/(TK + 1.0))*((TK + FN)/(TK + 2.0))*RXSQ
                                        TRM[K-1] = T*B[K-1]
                                        if abs(TRM[K-1]) < TST:
                                            _p2 = 80
                                            _j = 80
                                            break
                                        S = S + TRM[K-1]
                                        TK = TK + 2.0
                                    else: K = _r3.start + len(_r3)*_r3.step
                                    if _j:
                                        _j = 0; continue
                                _p2 = 80
                            if _p2 == 80:
                                S = (S + T1)*TSS
                                if XINC != 0.0:
                                    NX = int(XINC)
                                    NP = NN + 1
                                    if NX > NMAX:
                                        IERR_[oIERR] = 3
                                        NZ_[oNZ] = 0
                                        return
                                    if NN == 0:
                                        _p2 = 160
                                        continue
                                    XM = XINC - 1.0
                                    FX = X + XM
                                    for I in range(1, NX + 1):
                                        TRMR[I-1] = _pow(FX, -NP)
                                        S = S + TRMR[I-1]
                                        XM = XM - 1.0
                                        FX = X + XM
                                ANS_[oANS+MM] = S
                                if FN == 0.0:
                                    _p2 = 180
                                    continue
                                if MM == 1:
                                    return
                                for J in range(2, MM + 1):
                                    _p4 = 0
                                    while True:
                                        if _p4 == 0:
                                            FNP = FN
                                            FN = FN - 1.0
                                            TSS = TSS*XDMY
                                            T1 = TT
                                            if FN != 0.0:
                                                T1 = TT + 1.0/FN
                                            T = FNP*TA
                                            S = T*B[2]
                                            if not abs(S) < TST:
                                                TK = 3.0 + FNP
                                                _r5 = range(4, 23)
                                                for K in _r5:
                                                    TRM[K-1] = TRM[K-1]*FNP/TK
                                                    if abs(TRM[K-1]) < TST:
                                                        _p4 = 120
                                                        _j = 120
                                                        break
                                                    S = S + TRM[K-1]
                                                    TK = TK + 2.0
                                                else: K = _r5.start + len(_r5)*_r5.step
                                                if _j:
                                                    _j = 0; continue
                                            _p4 = 120
                                        if _p4 == 120:
                                            S = (S + T1)*TSS
                                            if XINC != 0.0:
                                                if FN == 0.0:
                                                    _p2 = 160
                                                    _j = 160
                                                    break
                                                XM = XINC - 1.0
                                                FX = X + XM
                                                for I in range(1, NX + 1):
                                                    TRMR[I-1] = TRMR[I-1]*FX
                                                    S = S + TRMR[I-1]
                                                    XM = XM - 1.0
                                                    FX = X + XM
                                            MX = MM - J + 1
                                            ANS_[oANS+MX] = S
                                            if FN == 0.0:
                                                _p2 = 180
                                                _j = 180
                                                break
                                        break
                                    if _j: break
                                if _j:
                                    _j = 0; continue
                                return
                            if _p2 == 160:
                                for I in range(1, NX + 1):
                                    S = S + 1.0/(X + NX - I)
                                _p2 = 180
                            if _p2 == 180:
                                if KODE == 2:
                                    if XDMY == X:
                                        return
                                    XQ = XDMY/X
                                    ANS_[oANS+1] = S - log(XQ)
                                    return
                                ANS_[oANS+1] = S - XDMLN
                                return
                            if _p2 == 200:
                                NN = int(FLN) + 1
                                NP = N + 1
                                T1 = (FNS + 1.0)*XLN
                                T = exp(-T1)
                                S = T
                                DEN = X
                                for I in range(1, NN + 1):
                                    DEN = DEN + 1.0
                                    TRM[I-1] = _pow(DEN, -NP)
                                    S = S + TRM[I-1]
                                ANS_[oANS+1] = S
                                if N == 0:
                                    if KODE == 2:
                                        ANS_[oANS+1] = S + XLN
                                if MM == 1:
                                    return
                                TOL = WDTOL/5.0
                                for J in range(2, MM + 1):
                                    _p6 = 0
                                    while True:
                                        if _p6 == 0:
                                            T = T/X
                                            S = T
                                            TOLS = T*TOL
                                            DEN = X
                                            for I in range(1, NN + 1):
                                                DEN = DEN + 1.0
                                                TRM[I-1] = TRM[I-1]/DEN
                                                S = S + TRM[I-1]
                                                if TRM[I-1] < TOLS:
                                                    _p6 = 240
                                                    _j = 240
                                                    break
                                            if _j:
                                                _j = 0; continue
                                            _p6 = 240
                                        if _p6 == 240:
                                            ANS_[oANS+J] = S
                                        break
                                return
                            break
                        if _j:
                            _j = 0; continue
                    ANS_[oANS+1] = _pow(X, -N - 1)
                    if MM != 1:
                        K = 1
                        for I in range(2, MM + 1):
                            ANS_[oANS+K+1] = ANS_[oANS+K]/X
                            K = K + 1
                    if N != 0:
                        return
                    if KODE == 2:
                        ANS_[oANS+1] = ANS_[oANS+1] + XLN
                    return
                if not T > 0.0:
                    NZ_[oNZ] = 0
                    IERR_[oIERR] = 2
                    return
                _p1 = 380
            if _p1 == 380:
                NZ_[oNZ] = NZ_[oNZ] + 1
                ANS_[oANS+MM] = 0.0
                MM = MM - 1
                if MM == 0:
                    return
                _j = 41
                break
            break
        if _j:
            _j = 0; continue
        break
