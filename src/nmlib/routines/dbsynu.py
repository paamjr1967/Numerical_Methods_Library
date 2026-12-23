from .._rt import cos, cosh, exp, log, sin, sinh, sqrt
from .d1mach import d1mach
from .dgamma import dgamma
from .xermsg import xermsg

HPI = 1.5707963267949
PI = 3.14159265358979
RTHPI = 0.797884560802865
X1 = 3.0
X2 = 20.0
CC = [0.577215664901533, -0.0420026350340952, -0.0421977345555443, 0.007218943246663, -0.0002152416741149, 
    -2.01348547807e-05, 1.133027232e-06, 6.116095e-09]

def dbsynu(_X, _FNU, _N, _Y):
    """Subsidiary to DBESY"""
    X = _X[0][_X[1]]
    FNU = _FNU[0][_FNU[1]]
    N = _N[0][_N[1]]
    I = INU = K = KK = NN = 0
    AK = ARG = A1 = A2 = BK = CBK = CCK = CK = COEF = CPT = CP1 = CP2 = 0.0
    CS = CS1 = CS2 = CX = DNU = DNU2 = ETEST = ETX = F = FC = FHS = FK = 0.0
    FKS = FLRX = FMU = FN = FX = G = G1 = G2 = P = PT = Q = RBK = 0.0
    RCK = RELB = RPT = RP1 = RP2 = RS = RS1 = RS2 = RX = S = SA = SB = 0.0
    SMU = SS = ST = S1 = S2 = TB = TM = TOL = T1 = T2 = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    A = [0.0]*120
    CB = [0.0]*120
    RB = [0.0]*120
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            AK = d1mach(([3], 0))
            TOL = max(AK, 1e-15)
            if X <= 0.0:
                xermsg((['SLATEC'], 0), (['DBSYNU'], 0), (['X NOT GREATER THAN ZERO'], 0), ([2], 0), ([1], 0))
                return
            if FNU < 0.0:
                xermsg((['SLATEC'], 0), (['DBSYNU'], 0), (['FNU NOT ZERO OR POSITIVE'], 0), ([2], 0), ([1], 0))
                return
            if N < 1:
                xermsg((['SLATEC'], 0), (['DBSYNU'], 0), (['N NOT GREATER THAN 0'], 0), ([2], 0), ([1], 0))
                return
            RX = 2.0/X
            INU = int(FNU + 0.5)
            DNU = FNU - INU
            if abs(DNU) == 0.5:
                _p1 = 260
                continue
            DNU2 = 0.0
            if not abs(DNU) < TOL:
                DNU2 = DNU*DNU
            if not X > X1:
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
                            G1 = -(S + S)
                        break
                else:
                    G1 = (T1 - T2)/DNU
                G2 = T1 + T2
                SMU = 1.0
                FC = 1.0/PI
                FLRX = log(RX)
                FMU = DNU*FLRX
                TM = 0.0
                if DNU != 0.0:
                    TM = sin(DNU*HPI)/DNU
                    TM = (DNU + DNU)*TM*TM
                    FC = DNU/sin(DNU*PI)
                    if FMU != 0.0:
                        SMU = sinh(FMU)/FMU
                F = FC*(G1*cosh(FMU) + G2*FLRX*SMU)
                FX = exp(FMU)
                P = FC*T1*FX
                Q = FC*T2/FX
                G = F + TM*Q
                AK = 1.0
                CK = 1.0
                BK = 1.0
                S1 = G
                S2 = P
                if not (INU > 0 or N > 1):
                    if X < TOL:
                        Y_[oY+1] = -S1
                        return
                    CX = X*X*0.25
                    while True:
                        F = (AK*F + P + Q)/(BK - DNU2)
                        P = P/(AK - DNU)
                        Q = Q/(AK + DNU)
                        G = F + TM*Q
                        CK = -(CK*CX/AK)
                        T1 = CK*G
                        S1 = S1 + T1
                        BK = BK + AK + AK + 1.0
                        AK = AK + 1.0
                        S = abs(T1)/(1.0 + abs(S1))
                        if S > TOL:
                            continue
                        break
                    Y_[oY+1] = -S1
                    return
                if not X < TOL:
                    CX = X*X*0.25
                    while True:
                        F = (AK*F + P + Q)/(BK - DNU2)
                        P = P/(AK - DNU)
                        Q = Q/(AK + DNU)
                        G = F + TM*Q
                        CK = -(CK*CX/AK)
                        T1 = CK*G
                        S1 = S1 + T1
                        T2 = CK*(P - AK*G)
                        S2 = S2 + T2
                        BK = BK + AK + AK + 1.0
                        AK = AK + 1.0
                        S = abs(T1)/(1.0 + abs(S1)) + abs(T2)/(1.0 + abs(S2))
                        if S > TOL:
                            continue
                        break
                S2 = -(S2*RX)
                S1 = -S1
            else:
                COEF = RTHPI/sqrt(X)
                if X > X2:
                    _p1 = 210
                    continue
                ETEST = cos(PI*DNU)/(PI*X*TOL)
                FKS = 1.0
                FHS = 0.25
                FK = 0.0
                RCK = 2.0
                CCK = X + X
                RP1 = 0.0
                CP1 = 0.0
                RP2 = 1.0
                CP2 = 0.0
                K = 0
                while True:
                    K = K + 1
                    FK = FK + 1.0
                    AK = (FHS - DNU2)/(FKS + FK)
                    PT = FK + 1.0
                    RBK = RCK/PT
                    CBK = CCK/PT
                    RPT = RP2
                    CPT = CP2
                    RP2 = RBK*RPT - CBK*CPT - AK*RP1
                    CP2 = CBK*RPT + RBK*CPT - AK*CP1
                    RP1 = RPT
                    CP1 = CPT
                    RB[K-1] = RBK
                    CB[K-1] = CBK
                    A[K-1] = AK
                    RCK = RCK + 2.0
                    FKS = FKS + FK + FK + 1.0
                    FHS = FHS + FK + FK
                    PT = max(abs(RP1), abs(CP1))
                    FC = (RP1/PT)**2 + (CP1/PT)**2
                    PT = PT*sqrt(FC)*FK
                    if ETEST > PT:
                        continue
                    break
                KK = K
                RS = 1.0
                CS = 0.0
                RP1 = 0.0
                CP1 = 0.0
                RP2 = 1.0
                CP2 = 0.0
                for I in range(1, K + 1):
                    RPT = RP2
                    CPT = CP2
                    RP2 = (RB[KK-1]*RPT - CB[KK-1]*CPT - RP1)/A[KK-1]
                    CP2 = (CB[KK-1]*RPT + RB[KK-1]*CPT - CP1)/A[KK-1]
                    RP1 = RPT
                    CP1 = CPT
                    RS = RS + RP2
                    CS = CS + CP2
                    KK = KK - 1
                PT = max(abs(RS), abs(CS))
                FC = (RS/PT)**2 + (CS/PT)**2
                PT = PT*sqrt(FC)
                RS1 = (RP2*(RS/PT) + CP2*(CS/PT))/PT
                CS1 = (CP2*(RS/PT) - RP2*(CS/PT))/PT
                FC = HPI*(DNU - 0.5) - X
                P = cos(FC)
                Q = sin(FC)
                S1 = (CS1*Q - RS1*P)*COEF
                if not (INU > 0 or N > 1):
                    Y_[oY+1] = S1
                    return
                PT = max(abs(RP2), abs(CP2))
                FC = (RP2/PT)**2 + (CP2/PT)**2
                PT = PT*sqrt(FC)
                RPT = DNU + 0.5 - (RP1*(RP2/PT) + CP1*(CP2/PT))/PT
                CPT = X - (CP1*(RP2/PT) - RP1*(CP2/PT))/PT
                CS2 = CS1*CPT - RS1*RPT
                RS2 = RPT*CS1 + RS1*CPT
                S2 = (RS2*Q + CS2*P)*COEF/X
            _p1 = 160
        if _p1 == 160:
            CK = (DNU + DNU + 2.0)/X
            if N == 1:
                INU = INU - 1
            if not INU > 0:
                if N > 1:
                    _p1 = 190
                    continue
                S1 = S2
            else:
                for I in range(1, INU + 1):
                    ST = S2
                    S2 = CK*S2 - S1
                    S1 = ST
                    CK = CK + RX
                if N == 1:
                    S1 = S2
            _p1 = 190
        if _p1 == 190:
            Y_[oY+1] = S1
            if N == 1:
                return
            Y_[oY+2] = S2
            if N == 2:
                return
            for I in range(3, N + 1):
                Y_[oY+I] = CK*Y_[oY+I-1] - Y_[oY+I-2]
                CK = CK + RX
            return
        if _p1 == 210:
            NN = 2
            if INU == 0 and N == 1:
                NN = 1
            DNU2 = DNU + DNU
            FMU = 0.0
            if not abs(DNU2) < TOL:
                FMU = DNU2*DNU2
            ARG = X - HPI*(DNU + 0.5)
            SA = sin(ARG)
            SB = cos(ARG)
            ETX = 8.0*X
            _r4 = range(1, NN + 1)
            for K in _r4:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        S1 = S2
                        T2 = (FMU - 1.0)/ETX
                        SS = T2
                        RELB = TOL*abs(T2)
                        T1 = ETX
                        S = 1.0
                        FN = 1.0
                        AK = 0.0
                        for J in range(1, 14):
                            T1 = T1 + ETX
                            AK = AK + 8.0
                            FN = FN + AK
                            T2 = -(T2*(FMU - FN)/T1)
                            S = S + T2
                            T1 = T1 + ETX
                            AK = AK + 8.0
                            FN = FN + AK
                            T2 = T2*(FMU - FN)/T1
                            SS = SS + T2
                            if abs(T2) <= RELB:
                                _p5 = 240
                                _j = 240
                                break
                        if _j:
                            _j = 0; continue
                        _p5 = 240
                    if _p5 == 240:
                        S2 = COEF*(S*SA + SS*SB)
                        FMU = FMU + 8.0*DNU + 4.0
                        TB = SA
                        SA = -SB
                        SB = TB
                    break
            else: K = _r4.start + len(_r4)*_r4.step
            if NN > 1:
                _p1 = 160
                continue
            S1 = S2
            _p1 = 190
            continue
        if _p1 == 260:
            COEF = RTHPI/sqrt(X)
            S1 = COEF*sin(X)
            S2 = -(COEF*cos(X))
            _p1 = 160
            continue
        break
