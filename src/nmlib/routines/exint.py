from .._rt import _idiv, exp, log, sqrt
from .i1mach import i1mach
from .psixn import psixn
from .r1mach import r1mach

def exint(_X, _N, _KODE, _M, _TOL, _EN, _NZ, _IERR):
    """Compute an M member sequence of exponential integrals E(N+K,X), K=0,1,...,M-1 for N .GE. 1 and X .GE. 0."""
    X = _X[0][_X[1]]
    N = _N[0][_N[1]]
    KODE = _KODE[0][_KODE[1]]
    M = _M[0][_M[1]]
    TOL = _TOL[0][_TOL[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    AA = AAMS = AH = AK = AT = BK = BT = CC = CNORM = CT = EM = EMX = 0.0
    ETOL = FNM = FX = PT = P1 = P2 = S = TX = XCUT = XLIM = XTOL = YT = 0.0
    Y1 = Y2 = 0.0
    I = IC = ICASE = ICT = IK = IND = IX = I1M = JSET = K = KK = KN = 0
    KS = ML = MU = ND = NM = 0
    EN_, oEN_ = _EN
    oEN = oEN_ - 1
    A = [0.0]*99
    B = [0.0]*99
    Y = [0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            ETOL = max(r1mach(([4], 0)), 5e-19)
            if X < 0.0:
                IERR_[oIERR] = 1
            if N < 1:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if M < 1:
                IERR_[oIERR] = 1
            if TOL < ETOL or TOL > 0.1:
                IERR_[oIERR] = 1
            if X == 0.0 and N == 1:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            I1M = -i1mach(([12], 0))
            PT = 2.3026*r1mach(([5], 0))*I1M
            XLIM = PT - 6.907755
            BT = PT + (N + M - 1)
            if BT > 1000.0:
                XLIM = PT - log(BT)
            XCUT = 2.0
            if ETOL > 2e-07:
                XCUT = 1.0
            if not X > XCUT:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if X == 0.0 and N > 1:
                            for I in range(1, M + 1):
                                EN_[oEN+I] = 1.0/(N + I - 2)
                            return
                        TX = X + 0.5
                        IX = int(TX)
                        ICASE = 2
                        if IX > N:
                            ICASE = 1
                        NM = N - ICASE + 1
                        ND = NM + 1
                        IND = 3 - ICASE
                        MU = M - IND
                        ML = 1
                        KS = ND
                        FNM = float(NM)
                        S = 0.0
                        XTOL = 3.0*TOL
                        if ND != 1:
                            XTOL = 0.3333*TOL
                            S = 1.0/FNM
                        AA = 1.0
                        AK = 1.0
                        IC = 35
                        if X < ETOL:
                            IC = 1
                        for I in range(1, IC + 1):
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    AA = -(AA*X/AK)
                                    if I != NM:
                                        S = S - AA/(AK - FNM)
                                        if not abs(AA) <= XTOL*abs(S):
                                            AK = AK + 1.0
                                            _j = 50
                                            break
                                        if I < 2:
                                            _p3 = 40
                                            continue
                                        if ND - 2 > I or I > ND - 1:
                                            _p2 = 60
                                            _j = 60
                                            break
                                        AK = AK + 1.0
                                        _j = 50
                                        break
                                    S = S + AA*(-log(X) + psixn(([ND], 0)))
                                    XTOL = 3.0*TOL
                                    _p3 = 40
                                if _p3 == 40:
                                    AK = AK + 1.0
                                break
                            if _j in (50,):
                                _j = 0; continue
                            if _j: break
                        if _j:
                            _j = 0; continue
                        if IC != 1:
                            IERR_[oIERR] = 2
                            return
                        _p2 = 60
                    if _p2 == 60:
                        if ND == 1:
                            S = S + (-log(X) + psixn(([1], 0)))
                        if KODE == 2:
                            S = S*exp(X)
                        EN_[oEN+1] = S
                        EMX = 1.0
                        if M != 1:
                            EN_[oEN+IND] = S
                            AA = float(KS)
                            if KODE == 1:
                                EMX = exp(-X)
                            _t4 = ICASE
                            if _t4 == 1:
                                _p1 = 220
                                _j = 220
                                break
                            if _t4 == 2:
                                _p1 = 240
                                _j = 240
                                break
                        if ICASE == 2:
                            return
                        if KODE == 1:
                            EMX = exp(-X)
                        EN_[oEN+1] = (EMX - S)/X
                        return
                    break
                if _j:
                    _j = 0; continue
            EMX = 1.0
            if KODE != 2:
                if not X <= XLIM:
                    NZ_[oNZ] = M
                    for I in range(1, M + 1):
                        EN_[oEN+I] = 0.0
                    return
                EMX = exp(-X)
            IX = int(X + 0.5)
            KN = N + M - 1
            if not KN <= IX:
                if N < IX and IX < KN:
                    _p1 = 170
                    continue
                if N >= IX:
                    _p1 = 160
                    continue
                IERR_[oIERR] = 2
                return
            ICASE = 1
            KS = KN
            ML = M - 1
            MU = -1
            IND = M
            if KN > 1:
                _p1 = 180
                continue
            _p1 = 150
        if _p1 == 150:
            KS = 2
            ICASE = 3
            _p1 = 180
            continue
        if _p1 == 160:
            ICASE = 2
            IND = 1
            KS = N
            MU = M - 1
            if N > 1:
                _p1 = 180
                continue
            if KN == 1:
                _p1 = 150
                continue
            IX = 2
            _p1 = 170
        if _p1 == 170:
            ICASE = 1
            KS = IX
            ML = IX - N
            IND = ML + 1
            MU = KN - IX
            _p1 = 180
        if _p1 == 180:
            IK = _idiv(KS, 2)
            AH = float(IK)
            JSET = 1 + KS - (IK + IK)
            IC = 0
            AA = AH + AH
            AAMS = AA - 1.0
            AAMS = AAMS*AAMS
            TX = X + X
            FX = TX + TX
            AK = AH
            XTOL = TOL
            if TOL <= 0.001:
                XTOL = 20.0*TOL
            CT = AAMS + FX*AH
            EM = (AH + 1.0)/((X + AA)*XTOL*sqrt(CT))
            BK = AA
            CC = AH*AH
            P1 = 0.0
            P2 = 1.0
            while True:
                if IC == 99:
                    IERR_[oIERR] = 2
                    return
                IC = IC + 1
                AK = AK + 1.0
                AT = BK/(BK + AK + CC + IC)
                BK = BK + AK + AK
                A[IC-1] = AT
                BT = (AK + AK + X)/(AK + 1.0)
                B[IC-1] = BT
                PT = P2
                P2 = BT*P2 - AT*P1
                P1 = PT
                CT = CT + FX
                EM = EM*AT*(1.0 - TX/CT)
                if EM*(AK + 1.0) > P1*P1:
                    continue
                break
            ICT = IC
            KK = IC + 1
            BT = TX/(CT + FX)
            Y2 = BK/(BK + CC + KK)*(P1/P2)*(1.0 - BT + 0.375*BT*BT)
            Y1 = 1.0
            _r5 = range(1, ICT + 1)
            for K in _r5:
                KK = KK - 1
                YT = Y1
                Y1 = (B[KK-1]*Y1 - Y2)/A[KK-1]
                Y2 = YT
            else: K = _r5.start + len(_r5)*_r5.step
            PT = Y2/Y1
            CNORM = 1.0 - PT*(AH + 1.0)/AA
            Y[0] = 1.0/(CNORM*AA + X)
            Y[1] = CNORM*Y[0]
            if ICASE == 3:
                EN_[oEN+1] = EMX*(1.0 - Y[0])/X
                return
            EN_[oEN+IND] = EMX*Y[JSET-1]
            if M == 1:
                return
            AA = float(KS)
            _t6 = ICASE
            if _t6 == 1:
                _p1 = 220
                continue
            if _t6 == 2:
                _p1 = 240
                continue
            EN_[oEN+1] = EMX*(1.0 - Y[0])/X
            return
        if _p1 == 220:
            K = IND - 1
            for I in range(1, ML + 1):
                AA = AA - 1.0
                EN_[oEN+K] = (EMX - AA*EN_[oEN+K+1])/X
                K = K - 1
            if MU <= 0:
                return
            AA = float(KS)
            _p1 = 240
        if _p1 == 240:
            K = IND
            for I in range(1, MU + 1):
                EN_[oEN+K+1] = (EMX - X*EN_[oEN+K])/AA
                AA = AA + 1.0
                K = K + 1
            return
        break
