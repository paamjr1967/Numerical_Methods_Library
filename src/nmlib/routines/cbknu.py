from .._rt import atan, cexp, clog, cos, csqrt, exp, log, sin, sqrt
from .ckscl import ckscl
from .cshch import cshch
from .cuchk import cuchk
from .gamln import gamln
from .i1mach import i1mach
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
CTWO = complex(2.0, 0.0)
CZERO = complex(0.0, 0.0)
FPI = 1.8976999933151775
HPI = 1.5707963267948966
PI = 3.141592653589793
RTHPI = 1.2533141373155003
R1 = 2.0
SPI = 1.909859317102744
TTH = 0.6666666666666666
KMAX = 30
CC = [0.5772156649015329, -0.04200263503409524, -0.04219773455554433, 0.0072189432466631, 
    -0.00021524167411495098, -2.013485478078824e-05, 1.133027231981696e-06, 6.116095104481416e-09]

def cbknu(_Z, _FNU, _KODE, _N, _Y, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to CAIRY, CBESH, CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    CCH_ = [complex(0.0, 0.0)]
    CSH_ = [complex(0.0, 0.0)]
    IDUM_ = [0]
    NW_ = [0]
    CK = COEF = CRSC = CS = CSCL = CZ = F = FMU = P = PT = P1 = P2 = complex(0.0, 0.0)
    Q = RZ = SMU = ST = S1 = S2 = ZD = CELM = complex(0.0, 0.0)
    AA = AK = ASCLE = A1 = A2 = BB = BK = CAZ = DNU = DNU2 = ETEST = FC = 0.0
    FHS = FK = FKS = G1 = G2 = P2I = P2M = P2R = RK = S = TM = T1 = 0.0
    T2 = XX = YY = HELIM = ELM = XD = YD = ALAS = AS = 0.0
    I = IFLAG = INU = K = KFLAG = KK = KODED = J = IC = INUB = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CSR = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CSS = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
    BRY = [0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            XX = Z.real
            YY = Z.imag
            CAZ = abs(Z)
            CSCL = complex(1.0/TOL, 0.0)
            CRSC = complex(TOL, 0.0)
            CSS[0] = CSCL
            CSS[1] = CONE
            CSS[2] = CRSC
            CSR[0] = CRSC
            CSR[1] = CONE
            CSR[2] = CSCL
            BRY[0] = 1000.0*r1mach(([1], 0))/TOL
            BRY[1] = 1.0/BRY[0]
            BRY[2] = r1mach(([2], 0))
            NZ_[oNZ] = 0
            IFLAG = 0
            KODED = KODE
            RZ = CTWO/Z
            INU = int(FNU + 0.5)
            DNU = FNU - INU
            if abs(DNU) != 0.5:
                DNU2 = 0.0
                if abs(DNU) > TOL:
                    DNU2 = DNU*DNU
                if CAZ > R1:
                    _p1 = 110
                    continue
                FC = 1.0
                SMU = clog(RZ)
                FMU = SMU*complex(DNU, 0.0)
                cshch(([FMU], 0), (CSH_, 0), (CCH_, 0))
                if DNU != 0.0:
                    FC = DNU*PI
                    FC = FC/sin(FC)
                    SMU = CSH_[0]*complex(1.0/DNU, 0.0)
                A2 = 1.0 + DNU
                T2 = exp(-gamln(([A2], 0), (IDUM_, 0)))
                T1 = 1.0/(T2*FC)
                if not abs(DNU) > 0.1:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            AK = 1.0
                            S = CC[0]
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
                G2 = 0.5*(T1 + T2)*FC
                G1 = G1*FC
                F = complex(G1, 0.0)*CCH_[0] + SMU*complex(G2, 0.0)
                PT = cexp(FMU)
                P = complex(0.5/T2, 0.0)*PT
                Q = complex(0.5/T1, 0.0)/PT
                S1 = F
                S2 = P
                AK = 1.0
                A1 = 1.0
                CK = CONE
                BK = 1.0 - DNU2
                if not (INU > 0 or N > 1):
                    if not CAZ < TOL:
                        CZ = Z*Z*complex(0.25, 0.0)
                        T1 = 0.25*CAZ*CAZ
                        while True:
                            F = (F*complex(AK, 0.0) + P + Q)*complex(1.0/BK, 0.0)
                            P = P*complex(1.0/(AK - DNU), 0.0)
                            Q = Q*complex(1.0/(AK + DNU), 0.0)
                            RK = 1.0/AK
                            CK = CK*CZ*complex(RK, 0.0)
                            S1 = S1 + CK*F
                            A1 = A1*T1*RK
                            BK = BK + AK + AK + 1.0
                            AK = AK + 1.0
                            if A1 > TOL:
                                continue
                            break
                    Y_[oY+1] = S1
                    if KODED == 1:
                        return
                    Y_[oY+1] = S1*cexp(Z)
                    return
                if not CAZ < TOL:
                    CZ = Z*Z*complex(0.25, 0.0)
                    T1 = 0.25*CAZ*CAZ
                    while True:
                        F = (F*complex(AK, 0.0) + P + Q)*complex(1.0/BK, 0.0)
                        P = P*complex(1.0/(AK - DNU), 0.0)
                        Q = Q*complex(1.0/(AK + DNU), 0.0)
                        RK = 1.0/AK
                        CK = CK*CZ*complex(RK, 0.0)
                        S1 = S1 + CK*F
                        S2 = S2 + CK*(P - F*complex(AK, 0.0))
                        A1 = A1*T1*RK
                        BK = BK + AK + AK + 1.0
                        AK = AK + 1.0
                        if A1 > TOL:
                            continue
                        break
                KFLAG = 2
                BK = SMU.real
                A1 = FNU + 1.0
                AK = A1*abs(BK)
                if AK > ALIM:
                    KFLAG = 3
                P2 = S2*CSS[KFLAG-1]
                S2 = P2*RZ
                S1 = S1*CSS[KFLAG-1]
                if KODED == 1:
                    _p1 = 210
                    continue
                F = cexp(Z)
                S1 = S1*F
                S2 = S2*F
                _p1 = 210
                continue
            _p1 = 110
        if _p1 == 110:
            COEF = complex(RTHPI, 0.0)/csqrt(Z)
            KFLAG = 2
            if KODED != 2:
                if XX > ALIM:
                    _p1 = 290
                    continue
                A1 = exp(-XX)*CSS[KFLAG-1].real
                PT = complex(A1, 0.0)*complex(cos(YY), -sin(YY))
                COEF = COEF*PT
            _p1 = 120
        if _p1 == 120:
            if abs(DNU) == 0.5:
                _p1 = 300
                continue
            AK = cos(PI*DNU)
            AK = abs(AK)
            if AK == 0.0:
                _p1 = 300
                continue
            FHS = abs(0.25 - DNU2)
            if FHS == 0.0:
                _p1 = 300
                continue
            T1 = (i1mach(([11], 0)) - 1)*r1mach(([5], 0))*3.321928094
            T1 = max(T1, 12.0)
            T1 = min(T1, 60.0)
            T2 = TTH*T1 - 6.0
            if XX == 0.0:
                T1 = HPI
            else:
                T1 = atan(YY/XX)
                T1 = abs(T1)
            if not T2 > CAZ:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        ETEST = AK/(PI*CAZ*TOL)
                        FK = 1.0
                        if ETEST < 1.0:
                            _p1 = 180
                            _j = 180
                            break
                        FKS = 2.0
                        RK = CAZ + CAZ + 2.0
                        A1 = 0.0
                        A2 = 1.0
                        _r5 = range(1, KMAX + 1)
                        for I in _r5:
                            AK = FHS/FKS
                            BK = RK/(FK + 1.0)
                            TM = A2
                            A2 = BK*A2 - AK*A1
                            A1 = TM
                            RK = RK + 2.0
                            FKS = FKS + FK + FK + 2.0
                            FHS = FHS + FK + FK
                            FK = FK + 1.0
                            TM = abs(A2)*FK
                            if ETEST < TM:
                                _p4 = 160
                                _j = 160
                                break
                        else: I = _r5.start + len(_r5)*_r5.step
                        if _j:
                            _j = 0; continue
                        NZ_[oNZ] = -2
                        return
                    if _p4 == 160:
                        FK = FK + SPI*T1*sqrt(T2/CAZ)
                        FHS = abs(0.25 - DNU2)
                    break
                if _j:
                    _j = 0; continue
            else:
                A2 = sqrt(CAZ)
                AK = FPI*AK/(TOL*sqrt(A2))
                AA = 3.0*T1/(1.0 + CAZ)
                BB = 14.7*T1/(28.0 + CAZ)
                AK = (log(AK) + CAZ*cos(AA)/(1.0 + 0.008*CAZ))/cos(BB)
                FK = 0.12125*AK*AK/CAZ + 1.5
            _p1 = 180
        if _p1 == 180:
            K = int(FK)
            FK = float(K)
            FKS = FK*FK
            P1 = CZERO
            P2 = complex(TOL, 0.0)
            CS = P2
            _r6 = range(1, K + 1)
            for I in _r6:
                A1 = FKS - FK
                A2 = (FKS + FK)/(A1 + FHS)
                RK = 2.0/(FK + 1.0)
                T1 = (FK + XX)*RK
                T2 = YY*RK
                PT = P2
                P2 = (P2*complex(T1, T2) - P1)*complex(A2, 0.0)
                P1 = PT
                CS = CS + P2
                FKS = A1 - FK + 1.0
                FK = FK - 1.0
            else: I = _r6.start + len(_r6)*_r6.step
            TM = abs(CS)
            PT = complex(1.0/TM, 0.0)
            S1 = PT*P2
            CS = CS.conjugate()*PT
            S1 = COEF*S1*CS
            if not (INU > 0 or N > 1):
                ZD = Z
                if IFLAG == 1:
                    _p1 = 270
                    continue
                _p1 = 240
                continue
            TM = abs(P2)
            PT = complex(1.0/TM, 0.0)
            P1 = PT*P1
            P2 = P2.conjugate()*PT
            PT = P1*P2
            S2 = S1*(CONE + (complex(DNU + 0.5, 0.0) - PT)/Z)
            _p1 = 210
        if _p1 == 210:
            CK = complex(DNU + 1.0, 0.0)*RZ
            if N == 1:
                INU = INU - 1
            if not INU > 0:
                if N == 1:
                    S1 = S2
                ZD = Z
                if IFLAG == 1:
                    _p1 = 270
                    continue
                _p1 = 240
                continue
            INUB = 1
            if IFLAG == 1:
                _p1 = 261
                continue
            _p1 = 225
        if _p1 == 225:
            P1 = CSR[KFLAG-1]
            ASCLE = BRY[KFLAG-1]
            _r7 = range(INUB, INU + 1)
            for I in _r7:
                ST = S2
                S2 = CK*S2 + S1
                S1 = ST
                CK = CK + RZ
                if not KFLAG >= 3:
                    P2 = S2*P1
                    P2R = P2.real
                    P2I = P2.imag
                    P2R = abs(P2R)
                    P2I = abs(P2I)
                    P2M = max(P2R, P2I)
                    if P2M <= ASCLE:
                        continue
                    KFLAG = KFLAG + 1
                    ASCLE = BRY[KFLAG-1]
                    S1 = S1*P1
                    S2 = P2
                    S1 = S1*CSS[KFLAG-1]
                    S2 = S2*CSS[KFLAG-1]
                    P1 = CSR[KFLAG-1]
            else: I = _r7.start + len(_r7)*_r7.step
            if N == 1:
                S1 = S2
            _p1 = 240
        if _p1 == 240:
            Y_[oY+1] = S1*CSR[KFLAG-1]
            if N == 1:
                return
            Y_[oY+2] = S2*CSR[KFLAG-1]
            if N == 2:
                return
            KK = 2
            _p1 = 250
        if _p1 == 250:
            KK = KK + 1
            if KK > N:
                return
            P1 = CSR[KFLAG-1]
            ASCLE = BRY[KFLAG-1]
            _r8 = range(KK, N + 1)
            for I in _r8:
                P2 = S2
                S2 = CK*S2 + S1
                S1 = P2
                CK = CK + RZ
                P2 = S2*P1
                Y_[oY+I] = P2
                if not KFLAG >= 3:
                    P2R = P2.real
                    P2I = P2.imag
                    P2R = abs(P2R)
                    P2I = abs(P2I)
                    P2M = max(P2R, P2I)
                    if P2M <= ASCLE:
                        continue
                    KFLAG = KFLAG + 1
                    ASCLE = BRY[KFLAG-1]
                    S1 = S1*P1
                    S2 = P2
                    S1 = S1*CSS[KFLAG-1]
                    S2 = S2*CSS[KFLAG-1]
                    P1 = CSR[KFLAG-1]
            else: I = _r8.start + len(_r8)*_r8.step
            return
        if _p1 == 261:
            HELIM = 0.5*ELIM
            ELM = exp(-ELIM)
            CELM = complex(ELM, 0.0)
            ASCLE = BRY[0]
            ZD = Z
            XD = XX
            YD = YY
            IC = -1
            J = 2
            _r9 = range(1, INU + 1)
            for I in _r9:
                _p10 = 0
                while True:
                    if _p10 == 0:
                        ST = S2
                        S2 = CK*S2 + S1
                        S1 = ST
                        CK = CK + RZ
                        AS = abs(S2)
                        ALAS = log(AS)
                        P2R = -XD + ALAS
                        if not P2R < -ELIM:
                            P2 = -ZD + clog(S2)
                            P2R = P2.real
                            P2I = P2.imag
                            P2M = exp(P2R)/TOL
                            P1 = complex(P2M, 0.0)*complex(cos(P2I), sin(P2I))
                            cuchk(([P1], 0), (NW_, 0), ([ASCLE], 0), _TOL)
                            if NW_[0] != 0:
                                _p10 = 263
                                continue
                            J = 3 - J
                            CY[J-1] = P1
                            if IC == I - 1:
                                _p1 = 264
                                _j = 264
                                break
                            IC = I
                            _j = 262
                            break
                        _p10 = 263
                    if _p10 == 263:
                        if not ALAS < HELIM:
                            XD = XD - ELIM
                            S1 = S1*CELM
                            S2 = S2*CELM
                            ZD = complex(XD, YD)
                    break
                if _j in (262,):
                    _j = 0; continue
                if _j: break
            else: I = _r9.start + len(_r9)*_r9.step
            if _j:
                _j = 0; continue
            if N == 1:
                S1 = S2
            _p1 = 270
            continue
        if _p1 == 264:
            KFLAG = 1
            INUB = I + 1
            S2 = CY[J-1]
            J = 3 - J
            S1 = CY[J-1]
            if INUB <= INU:
                _p1 = 225
                continue
            if N == 1:
                S1 = S2
            _p1 = 240
            continue
        if _p1 == 270:
            Y_[oY+1] = S1
            if N != 1:
                Y_[oY+2] = S2
            ASCLE = BRY[0]
            ckscl(([ZD], 0), _FNU, _N, _Y, _NZ, ([RZ], 0), ([ASCLE], 0), _TOL, _ELIM)
            INU = N - NZ_[oNZ]
            if INU <= 0:
                return
            KK = NZ_[oNZ] + 1
            S1 = Y_[oY+KK]
            Y_[oY+KK] = S1*CSR[0]
            if INU == 1:
                return
            KK = NZ_[oNZ] + 2
            S2 = Y_[oY+KK]
            Y_[oY+KK] = S2*CSR[0]
            if INU == 2:
                return
            T2 = FNU + (KK - 1)
            CK = complex(T2, 0.0)*RZ
            KFLAG = 1
            _p1 = 250
            continue
        if _p1 == 290:
            KODED = 2
            IFLAG = 1
            KFLAG = 2
            _p1 = 120
            continue
        if _p1 == 300:
            S1 = COEF
            S2 = COEF
            _p1 = 210
            continue
        break
