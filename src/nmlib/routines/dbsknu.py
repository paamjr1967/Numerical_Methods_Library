from .._rt import cos, cosh, exp, log, sin, sinh, sqrt
from .d1mach import d1mach
from .dgamma import dgamma
from .i1mach import i1mach
from .xermsg import xermsg

PI = 3.14159265358979
RTHPI = 1.2533141373155
X1 = 2.0
X2 = 17.0
CC = [0.577215664901533, -0.0420026350340952, -0.0421977345555443, 0.007218943246663, -0.0002152416741149, 
    -2.01348547807e-05, 1.133027232e-06, 6.116095e-09]

def dbsknu(_X, _FNU, _KODE, _N, _Y, _NZ):
    """Subsidiary to DBESK"""
    X = _X[0][_X[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    I = IFLAG = INU = K = KK = KODED = NN = 0
    AK = A1 = A2 = BK = CK = COEF = CX = DK = DNU = DNU2 = ELIM = ETEST = 0.0
    EX = F = FC = FHS = FK = FKS = FLRX = FMU = G1 = G2 = P = PT = 0.0
    P1 = P2 = Q = RX = S = SMU = SQK = ST = S1 = S2 = TM = TOL = 0.0
    T1 = T2 = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    A = [0.0]*160
    B = [0.0]*160
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            KK = -i1mach(([15], 0))
            ELIM = 2.303*(KK*d1mach(([5], 0)) - 3.0)
            AK = d1mach(([3], 0))
            TOL = max(AK, 1e-15)
            if X <= 0.0:
                xermsg((['SLATEC'], 0), (['DBSKNU'], 0), (['X NOT GREATER THAN ZERO'], 0), ([2], 0), ([1], 0))
                return
            if FNU < 0.0:
                xermsg((['SLATEC'], 0), (['DBSKNU'], 0), (['FNU NOT ZERO OR POSITIVE'], 0), ([2], 0), ([1], 0))
                return
            if KODE < 1 or KODE > 2:
                xermsg((['SLATEC'], 0), (['DBSKNU'], 0), (['KODE NOT 1 OR 2'], 0), ([2], 0), ([1], 0))
                return
            if N < 1:
                xermsg((['SLATEC'], 0), (['DBSKNU'], 0), (['N NOT GREATER THAN 0'], 0), ([2], 0), ([1], 0))
                return
            NZ_[oNZ] = 0
            IFLAG = 0
            KODED = KODE
            RX = 2.0/X
            INU = int(FNU + 0.5)
            DNU = FNU - INU
            if abs(DNU) != 0.5:
                DNU2 = 0.0
                if not abs(DNU) < TOL:
                    DNU2 = DNU*DNU
                if X > X1:
                    _p1 = 120
                    continue
                A1 = 1.0 - DNU
                A2 = 1.0 + DNU
                T1 = 1.0/dgamma(([A1], 0))
                T2 = 1.0/dgamma(([A2], 0))
                if not abs(DNU) > 0.1:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            S = CC[0]
                            AK = 1.0
                            _r3 = range(2, 9)
                            for K in _r3:
                                AK = AK*DNU2
                                TM = CC[K-1]*AK
                                S = S + TM
                                if abs(TM) < TOL:
                                    _p2 = 30
                                    _j = 30
                                    break
                            else: K = _r3.start + len(_r3)*_r3.step
                            if _j:
                                _j = 0; continue
                            _p2 = 30
                        if _p2 == 30:
                            G1 = -S
                        break
                else:
                    G1 = (T1 - T2)/(DNU + DNU)
                G2 = (T1 + T2)*0.5
                SMU = 1.0
                FC = 1.0
                FLRX = log(RX)
                FMU = DNU*FLRX
                if DNU != 0.0:
                    FC = DNU*PI
                    FC = FC/sin(FC)
                    if FMU != 0.0:
                        SMU = sinh(FMU)/FMU
                F = FC*(G1*cosh(FMU) + G2*FLRX*SMU)
                FC = exp(FMU)
                P = 0.5*FC/T2
                Q = 0.5/(FC*T1)
                AK = 1.0
                CK = 1.0
                BK = 1.0
                S1 = F
                S2 = P
                if not (INU > 0 or N > 1):
                    if not X < TOL:
                        CX = X*X*0.25
                        while True:
                            F = (AK*F + P + Q)/(BK - DNU2)
                            P = P/(AK - DNU)
                            Q = Q/(AK + DNU)
                            CK = CK*CX/AK
                            T1 = CK*F
                            S1 = S1 + T1
                            BK = BK + AK + AK + 1.0
                            AK = AK + 1.0
                            S = abs(T1)/(1.0 + abs(S1))
                            if S > TOL:
                                continue
                            break
                    Y_[oY+1] = S1
                    if KODED == 1:
                        return
                    Y_[oY+1] = S1*exp(X)
                    return
                if not X < TOL:
                    CX = X*X*0.25
                    while True:
                        F = (AK*F + P + Q)/(BK - DNU2)
                        P = P/(AK - DNU)
                        Q = Q/(AK + DNU)
                        CK = CK*CX/AK
                        T1 = CK*F
                        S1 = S1 + T1
                        T2 = CK*(P - AK*F)
                        S2 = S2 + T2
                        BK = BK + AK + AK + 1.0
                        AK = AK + 1.0
                        S = abs(T1)/(1.0 + abs(S1)) + abs(T2)/(1.0 + abs(S2))
                        if S > TOL:
                            continue
                        break
                S2 = S2*RX
                if KODED == 1:
                    _p1 = 170
                    continue
                F = exp(X)
                S1 = S1*F
                S2 = S2*F
                _p1 = 170
                continue
            _p1 = 120
        if _p1 == 120:
            COEF = RTHPI/sqrt(X)
            if KODED != 2:
                if X > ELIM:
                    _p1 = 330
                    continue
                COEF = COEF*exp(-X)
            if abs(DNU) == 0.5:
                _p1 = 340
                continue
            if X > X2:
                _p1 = 280
                continue
            ETEST = cos(PI*DNU)/(PI*X*TOL)
            FKS = 1.0
            FHS = 0.25
            FK = 0.0
            CK = X + X + 2.0
            P1 = 0.0
            P2 = 1.0
            K = 0
            while True:
                K = K + 1
                FK = FK + 1.0
                AK = (FHS - DNU2)/(FKS + FK)
                BK = CK/(FK + 1.0)
                PT = P2
                P2 = BK*P2 - AK*P1
                P1 = PT
                A[K-1] = AK
                B[K-1] = BK
                CK = CK + 2.0
                FKS = FKS + FK + FK + 1.0
                FHS = FHS + FK + FK
                if ETEST > FK*P1:
                    continue
                break
            KK = K
            S = 1.0
            P1 = 0.0
            P2 = 1.0
            for I in range(1, K + 1):
                PT = P2
                P2 = (B[KK-1]*P2 - P1)/A[KK-1]
                P1 = PT
                S = S + P2
                KK = KK - 1
            S1 = COEF*(P2/S)
            if not (INU > 0 or N > 1):
                _p1 = 200
                continue
            S2 = S1*(X + DNU + 0.5 - P1/P2)/X
            _p1 = 170
        if _p1 == 170:
            CK = (DNU + DNU + 2.0)/X
            if N == 1:
                INU = INU - 1
            if not INU > 0:
                if N > 1:
                    _p1 = 200
                    continue
                S1 = S2
            else:
                for I in range(1, INU + 1):
                    ST = S2
                    S2 = CK*S2 + S1
                    S1 = ST
                    CK = CK + RX
                if N == 1:
                    S1 = S2
            _p1 = 200
        if _p1 == 200:
            if IFLAG != 1:
                Y_[oY+1] = S1
                if N == 1:
                    return
                Y_[oY+2] = S2
                if N == 2:
                    return
                for I in range(3, N + 1):
                    Y_[oY+I] = CK*Y_[oY+I-1] + Y_[oY+I-2]
                    CK = CK + RX
                return
            S = -X + log(S1)
            Y_[oY+1] = 0.0
            NZ_[oNZ] = 1
            if not S < -ELIM:
                Y_[oY+1] = exp(S)
                NZ_[oNZ] = 0
            if N == 1:
                return
            S = -X + log(S2)
            Y_[oY+2] = 0.0
            NZ_[oNZ] = NZ_[oNZ] + 1
            if not S < -ELIM:
                NZ_[oNZ] = NZ_[oNZ] - 1
                Y_[oY+2] = exp(S)
            if N == 2:
                return
            KK = 2
            if not NZ_[oNZ] < 2:
                for I in range(3, N + 1):
                    KK = I
                    ST = S2
                    S2 = CK*S2 + S1
                    S1 = ST
                    CK = CK + RX
                    S = -X + log(S2)
                    NZ_[oNZ] = NZ_[oNZ] + 1
                    Y_[oY+I] = 0.0
                    if not S < -ELIM:
                        Y_[oY+I] = exp(S)
                        NZ_[oNZ] = NZ_[oNZ] - 1
                        _p1 = 260
                        _j = 260
                        break
                if _j:
                    _j = 0; continue
                return
            _p1 = 260
        if _p1 == 260:
            if KK == N:
                return
            S2 = S2*CK + S1
            CK = CK + RX
            KK = KK + 1
            Y_[oY+KK] = exp(-X + log(S2))
            if KK == N:
                return
            KK = KK + 1
            for I in range(KK, N + 1):
                Y_[oY+I] = CK*Y_[oY+I-1] + Y_[oY+I-2]
                CK = CK + RX
            return
        if _p1 == 280:
            NN = 2
            if INU == 0 and N == 1:
                NN = 1
            DNU2 = DNU + DNU
            FMU = 0.0
            if not abs(DNU2) < TOL:
                FMU = DNU2*DNU2
            EX = X*8.0
            S2 = 0.0
            _r4 = range(1, NN + 1)
            for K in _r4:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        S1 = S2
                        S = 1.0
                        AK = 0.0
                        CK = 1.0
                        SQK = 1.0
                        DK = EX
                        for J in range(1, 31):
                            CK = CK*(FMU - SQK)/DK
                            S = S + CK
                            DK = DK + EX
                            AK = AK + 8.0
                            SQK = SQK + AK
                            if abs(CK) < TOL:
                                _p5 = 310
                                _j = 310
                                break
                        if _j:
                            _j = 0; continue
                        _p5 = 310
                    if _p5 == 310:
                        S2 = S*COEF
                        FMU = FMU + 8.0*DNU + 4.0
                    break
            else: K = _r4.start + len(_r4)*_r4.step
            if NN > 1:
                _p1 = 170
                continue
            S1 = S2
            _p1 = 200
            continue
        if _p1 == 330:
            KODED = 2
            IFLAG = 1
            _p1 = 120
            continue
        if _p1 == 340:
            S1 = COEF
            S2 = COEF
            _p1 = 170
            continue
        break
