from .._rt import atan, cos, exp, log, sin, sqrt
from .d1mach import d1mach
from .dgamln import dgamln
from .i1mach import i1mach
from .zabs import zabs
from .zdiv import zdiv
from .zexp import zexp
from .zkscl import zkscl
from .zlog import zlog
from .zmlt import zmlt
from .zshch import zshch
from .zsqrt import zsqrt
from .zuchk import zuchk

CONEI = 0.0
CONER = 1.0
CTWOR = 2.0
CZEROI = 0.0
CZEROR = 0.0
DPI = 3.141592653589793
FPI = 1.8976999933151775
HPI = 1.5707963267948966
RTHPI = 1.2533141373155003
R1 = 2.0
SPI = 1.909859317102744
TTH = 0.6666666666666666
KMAX = 30
CC = [0.5772156649015329, -0.04200263503409524, -0.04219773455554433, 0.0072189432466631, 
    -0.00021524167411495098, -2.013485478078824e-05, 1.133027231981696e-06, 6.116095104481416e-09]

def zbknu(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZAIRY, ZBESH, ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    CCHI_ = [0.0]
    CCHR_ = [0.0]
    COEFI_ = [0.0]
    COEFR_ = [0.0]
    CSHI_ = [0.0]
    CSHR_ = [0.0]
    CZI_ = [0.0]
    CZR_ = [0.0]
    FI_ = [0.0]
    FR_ = [0.0]
    PTI_ = [0.0]
    PTR_ = [0.0]
    SMUI_ = [0.0]
    SMUR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    S1I_ = [0.0]
    S1R_ = [0.0]
    S2I_ = [0.0]
    S2R_ = [0.0]
    IDUM_ = [0]
    NW_ = [0]
    AA = AK = ASCLE = A1 = A2 = BB = BK = CAZ = CBI = CBR = CKI = CKR = 0.0
    CRSCR = CSCLR = CSI = CSR = DNU = DNU2 = ETEST = FC = FHS = FK = FKS = FMUI = 0.0
    FMUR = G1 = G2 = PI = PR = P1I = P1R = P2I = P2M = P2R = QI = QR = 0.0
    RAK = RCAZ = RZI = RZR = S = TM = T1 = T2 = ELM = CELMR = ZDR = ZDI = 0.0
    AS = ALAS = HELIM = 0.0
    I = IFLAG = INU = K = KFLAG = KK = KODED = J = IC = INUB = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    BRY = [0.0, 0.0, 0.0]
    CSRR = [0.0, 0.0, 0.0]
    CSSR = [0.0, 0.0, 0.0]
    CYR = [0.0, 0.0]
    CYI = [0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            CAZ = zabs(_ZR, _ZI)
            CSCLR = 1.0/TOL
            CRSCR = TOL
            CSSR[0] = CSCLR
            CSSR[1] = 1.0
            CSSR[2] = CRSCR
            CSRR[0] = CRSCR
            CSRR[1] = 1.0
            CSRR[2] = CSCLR
            BRY[0] = 1000.0*d1mach(([1], 0))/TOL
            BRY[1] = 1.0/BRY[0]
            BRY[2] = d1mach(([2], 0))
            NZ_[oNZ] = 0
            IFLAG = 0
            KODED = KODE
            RCAZ = 1.0/CAZ
            STR_[0] = ZR*RCAZ
            STI_[0] = -(ZI*RCAZ)
            RZR = (STR_[0] + STR_[0])*RCAZ
            RZI = (STI_[0] + STI_[0])*RCAZ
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
                zlog(([RZR], 0), ([RZI], 0), (SMUR_, 0), (SMUI_, 0), (IDUM_, 0))
                FMUR = SMUR_[0]*DNU
                FMUI = SMUI_[0]*DNU
                zshch(([FMUR], 0), ([FMUI], 0), (CSHR_, 0), (CSHI_, 0), (CCHR_, 0), (CCHI_, 0))
                if DNU != 0.0:
                    FC = DNU*DPI
                    FC = FC/sin(FC)
                    SMUR_[0] = CSHR_[0]/DNU
                    SMUI_[0] = CSHI_[0]/DNU
                A2 = 1.0 + DNU
                T2 = exp(-dgamln(([A2], 0), (IDUM_, 0)))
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
                G2 = (T1 + T2)*0.5
                FR_[0] = FC*(CCHR_[0]*G1 + SMUR_[0]*G2)
                FI_[0] = FC*(CCHI_[0]*G1 + SMUI_[0]*G2)
                zexp(([FMUR], 0), ([FMUI], 0), (STR_, 0), (STI_, 0))
                PR = 0.5*STR_[0]/T2
                PI = 0.5*STI_[0]/T2
                zdiv(([0.5], 0), ([0.0], 0), (STR_, 0), (STI_, 0), (PTR_, 0), (PTI_, 0))
                QR = PTR_[0]/T1
                QI = PTI_[0]/T1
                S1R_[0] = FR_[0]
                S1I_[0] = FI_[0]
                S2R_[0] = PR
                S2I_[0] = PI
                AK = 1.0
                A1 = 1.0
                CKR = CONER
                CKI = CONEI
                BK = 1.0 - DNU2
                if not (INU > 0 or N > 1):
                    if not CAZ < TOL:
                        zmlt(_ZR, _ZI, _ZR, _ZI, (CZR_, 0), (CZI_, 0))
                        CZR_[0] = 0.25*CZR_[0]
                        CZI_[0] = 0.25*CZI_[0]
                        T1 = 0.25*CAZ*CAZ
                        while True:
                            FR_[0] = (FR_[0]*AK + PR + QR)/BK
                            FI_[0] = (FI_[0]*AK + PI + QI)/BK
                            STR_[0] = 1.0/(AK - DNU)
                            PR = PR*STR_[0]
                            PI = PI*STR_[0]
                            STR_[0] = 1.0/(AK + DNU)
                            QR = QR*STR_[0]
                            QI = QI*STR_[0]
                            STR_[0] = CKR*CZR_[0] - CKI*CZI_[0]
                            RAK = 1.0/AK
                            CKI = (CKR*CZI_[0] + CKI*CZR_[0])*RAK
                            CKR = STR_[0]*RAK
                            S1R_[0] = CKR*FR_[0] - CKI*FI_[0] + S1R_[0]
                            S1I_[0] = CKR*FI_[0] + CKI*FR_[0] + S1I_[0]
                            A1 = A1*T1*RAK
                            BK = BK + AK + AK + 1.0
                            AK = AK + 1.0
                            if A1 > TOL:
                                continue
                            break
                    YR_[oYR+1] = S1R_[0]
                    YI_[oYI+1] = S1I_[0]
                    if KODED == 1:
                        return
                    zexp(_ZR, _ZI, (STR_, 0), (STI_, 0))
                    zmlt((S1R_, 0), (S1I_, 0), (STR_, 0), (STI_, 0), (YR_, oYR+1), (YI_, oYI+1))
                    return
                if not CAZ < TOL:
                    zmlt(_ZR, _ZI, _ZR, _ZI, (CZR_, 0), (CZI_, 0))
                    CZR_[0] = 0.25*CZR_[0]
                    CZI_[0] = 0.25*CZI_[0]
                    T1 = 0.25*CAZ*CAZ
                    while True:
                        FR_[0] = (FR_[0]*AK + PR + QR)/BK
                        FI_[0] = (FI_[0]*AK + PI + QI)/BK
                        STR_[0] = 1.0/(AK - DNU)
                        PR = PR*STR_[0]
                        PI = PI*STR_[0]
                        STR_[0] = 1.0/(AK + DNU)
                        QR = QR*STR_[0]
                        QI = QI*STR_[0]
                        STR_[0] = CKR*CZR_[0] - CKI*CZI_[0]
                        RAK = 1.0/AK
                        CKI = (CKR*CZI_[0] + CKI*CZR_[0])*RAK
                        CKR = STR_[0]*RAK
                        S1R_[0] = CKR*FR_[0] - CKI*FI_[0] + S1R_[0]
                        S1I_[0] = CKR*FI_[0] + CKI*FR_[0] + S1I_[0]
                        STR_[0] = PR - FR_[0]*AK
                        STI_[0] = PI - FI_[0]*AK
                        S2R_[0] = CKR*STR_[0] - CKI*STI_[0] + S2R_[0]
                        S2I_[0] = CKR*STI_[0] + CKI*STR_[0] + S2I_[0]
                        A1 = A1*T1*RAK
                        BK = BK + AK + AK + 1.0
                        AK = AK + 1.0
                        if A1 > TOL:
                            continue
                        break
                KFLAG = 2
                A1 = FNU + 1.0
                AK = A1*abs(SMUR_[0])
                if AK > ALIM:
                    KFLAG = 3
                STR_[0] = CSSR[KFLAG-1]
                P2R = S2R_[0]*STR_[0]
                P2I = S2I_[0]*STR_[0]
                zmlt(([P2R], 0), ([P2I], 0), ([RZR], 0), ([RZI], 0), (S2R_, 0), (S2I_, 0))
                S1R_[0] = S1R_[0]*STR_[0]
                S1I_[0] = S1I_[0]*STR_[0]
                if KODED == 1:
                    _p1 = 210
                    continue
                zexp(_ZR, _ZI, (FR_, 0), (FI_, 0))
                zmlt((S1R_, 0), (S1I_, 0), (FR_, 0), (FI_, 0), (S1R_, 0), (S1I_, 0))
                zmlt((S2R_, 0), (S2I_, 0), (FR_, 0), (FI_, 0), (S2R_, 0), (S2I_, 0))
                _p1 = 210
                continue
            _p1 = 110
        if _p1 == 110:
            zsqrt(_ZR, _ZI, (STR_, 0), (STI_, 0))
            zdiv(([RTHPI], 0), ([CZEROI], 0), (STR_, 0), (STI_, 0), (COEFR_, 0), (COEFI_, 0))
            KFLAG = 2
            if KODED != 2:
                if ZR > ALIM:
                    _p1 = 290
                    continue
                STR_[0] = exp(-ZR)*CSSR[KFLAG-1]
                STI_[0] = -(STR_[0]*sin(ZI))
                STR_[0] = STR_[0]*cos(ZI)
                zmlt((COEFR_, 0), (COEFI_, 0), (STR_, 0), (STI_, 0), (COEFR_, 0), (COEFI_, 0))
            _p1 = 120
        if _p1 == 120:
            if abs(DNU) == 0.5:
                _p1 = 300
                continue
            AK = cos(DPI*DNU)
            AK = abs(AK)
            if AK == CZEROR:
                _p1 = 300
                continue
            FHS = abs(0.25 - DNU2)
            if FHS == CZEROR:
                _p1 = 300
                continue
            T1 = float(i1mach(([14], 0)) - 1)
            T1 = T1*d1mach(([5], 0))*3.321928094
            T1 = max(T1, 12.0)
            T1 = min(T1, 60.0)
            T2 = TTH*T1 - 6.0
            if ZR == 0.0:
                T1 = HPI
            else:
                T1 = atan(ZI/ZR)
                T1 = abs(T1)
            if not T2 > CAZ:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        ETEST = AK/(DPI*CAZ*TOL)
                        FK = CONER
                        if ETEST < CONER:
                            _p1 = 180
                            _j = 180
                            break
                        FKS = CTWOR
                        CKR = CAZ + CAZ + CTWOR
                        P1R = CZEROR
                        P2R = CONER
                        _r5 = range(1, KMAX + 1)
                        for I in _r5:
                            AK = FHS/FKS
                            CBR = CKR/(FK + CONER)
                            PTR_[0] = P2R
                            P2R = CBR*P2R - P1R*AK
                            P1R = PTR_[0]
                            CKR = CKR + CTWOR
                            FKS = FKS + FK + FK + CTWOR
                            FHS = FHS + FK + FK
                            FK = FK + CONER
                            STR_[0] = abs(P2R)*FK
                            if ETEST < STR_[0]:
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
            P1R = CZEROR
            P1I = CZEROI
            P2R = TOL
            P2I = CZEROI
            CSR = P2R
            CSI = P2I
            _r6 = range(1, K + 1)
            for I in _r6:
                A1 = FKS - FK
                AK = (FKS + FK)/(A1 + FHS)
                RAK = 2.0/(FK + CONER)
                CBR = (FK + ZR)*RAK
                CBI = ZI*RAK
                PTR_[0] = P2R
                PTI_[0] = P2I
                P2R = (PTR_[0]*CBR - PTI_[0]*CBI - P1R)*AK
                P2I = (PTI_[0]*CBR + PTR_[0]*CBI - P1I)*AK
                P1R = PTR_[0]
                P1I = PTI_[0]
                CSR = CSR + P2R
                CSI = CSI + P2I
                FKS = A1 - FK + CONER
                FK = FK - CONER
            else: I = _r6.start + len(_r6)*_r6.step
            TM = zabs(([CSR], 0), ([CSI], 0))
            PTR_[0] = 1.0/TM
            S1R_[0] = P2R*PTR_[0]
            S1I_[0] = P2I*PTR_[0]
            CSR = CSR*PTR_[0]
            CSI = -(CSI*PTR_[0])
            zmlt((COEFR_, 0), (COEFI_, 0), (S1R_, 0), (S1I_, 0), (STR_, 0), (STI_, 0))
            zmlt((STR_, 0), (STI_, 0), ([CSR], 0), ([CSI], 0), (S1R_, 0), (S1I_, 0))
            if not (INU > 0 or N > 1):
                ZDR = ZR
                ZDI = ZI
                if IFLAG == 1:
                    _p1 = 270
                    continue
                _p1 = 240
                continue
            TM = zabs(([P2R], 0), ([P2I], 0))
            PTR_[0] = 1.0/TM
            P1R = P1R*PTR_[0]
            P1I = P1I*PTR_[0]
            P2R = P2R*PTR_[0]
            P2I = -(P2I*PTR_[0])
            zmlt(([P1R], 0), ([P1I], 0), ([P2R], 0), ([P2I], 0), (PTR_, 0), (PTI_, 0))
            STR_[0] = DNU + 0.5 - PTR_[0]
            STI_[0] = -PTI_[0]
            zdiv((STR_, 0), (STI_, 0), _ZR, _ZI, (STR_, 0), (STI_, 0))
            STR_[0] = STR_[0] + 1.0
            zmlt((STR_, 0), (STI_, 0), (S1R_, 0), (S1I_, 0), (S2R_, 0), (S2I_, 0))
            _p1 = 210
        if _p1 == 210:
            STR_[0] = DNU + 1.0
            CKR = STR_[0]*RZR
            CKI = STR_[0]*RZI
            if N == 1:
                INU = INU - 1
            if not INU > 0:
                if not N > 1:
                    S1R_[0] = S2R_[0]
                    S1I_[0] = S2I_[0]
                ZDR = ZR
                ZDI = ZI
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
            P1R = CSRR[KFLAG-1]
            ASCLE = BRY[KFLAG-1]
            _r7 = range(INUB, INU + 1)
            for I in _r7:
                STR_[0] = S2R_[0]
                STI_[0] = S2I_[0]
                S2R_[0] = CKR*STR_[0] - CKI*STI_[0] + S1R_[0]
                S2I_[0] = CKR*STI_[0] + CKI*STR_[0] + S1I_[0]
                S1R_[0] = STR_[0]
                S1I_[0] = STI_[0]
                CKR = CKR + RZR
                CKI = CKI + RZI
                if not KFLAG >= 3:
                    P2R = S2R_[0]*P1R
                    P2I = S2I_[0]*P1R
                    STR_[0] = abs(P2R)
                    STI_[0] = abs(P2I)
                    P2M = max(STR_[0], STI_[0])
                    if P2M <= ASCLE:
                        continue
                    KFLAG = KFLAG + 1
                    ASCLE = BRY[KFLAG-1]
                    S1R_[0] = S1R_[0]*P1R
                    S1I_[0] = S1I_[0]*P1R
                    S2R_[0] = P2R
                    S2I_[0] = P2I
                    STR_[0] = CSSR[KFLAG-1]
                    S1R_[0] = S1R_[0]*STR_[0]
                    S1I_[0] = S1I_[0]*STR_[0]
                    S2R_[0] = S2R_[0]*STR_[0]
                    S2I_[0] = S2I_[0]*STR_[0]
                    P1R = CSRR[KFLAG-1]
            else: I = _r7.start + len(_r7)*_r7.step
            if N == 1:
                S1R_[0] = S2R_[0]
                S1I_[0] = S2I_[0]
            _p1 = 240
        if _p1 == 240:
            STR_[0] = CSRR[KFLAG-1]
            YR_[oYR+1] = S1R_[0]*STR_[0]
            YI_[oYI+1] = S1I_[0]*STR_[0]
            if N == 1:
                return
            YR_[oYR+2] = S2R_[0]*STR_[0]
            YI_[oYI+2] = S2I_[0]*STR_[0]
            if N == 2:
                return
            KK = 2
            _p1 = 250
        if _p1 == 250:
            KK = KK + 1
            if KK > N:
                return
            P1R = CSRR[KFLAG-1]
            ASCLE = BRY[KFLAG-1]
            _r8 = range(KK, N + 1)
            for I in _r8:
                P2R = S2R_[0]
                P2I = S2I_[0]
                S2R_[0] = CKR*P2R - CKI*P2I + S1R_[0]
                S2I_[0] = CKI*P2R + CKR*P2I + S1I_[0]
                S1R_[0] = P2R
                S1I_[0] = P2I
                CKR = CKR + RZR
                CKI = CKI + RZI
                P2R = S2R_[0]*P1R
                P2I = S2I_[0]*P1R
                YR_[oYR+I] = P2R
                YI_[oYI+I] = P2I
                if not KFLAG >= 3:
                    STR_[0] = abs(P2R)
                    STI_[0] = abs(P2I)
                    P2M = max(STR_[0], STI_[0])
                    if P2M <= ASCLE:
                        continue
                    KFLAG = KFLAG + 1
                    ASCLE = BRY[KFLAG-1]
                    S1R_[0] = S1R_[0]*P1R
                    S1I_[0] = S1I_[0]*P1R
                    S2R_[0] = P2R
                    S2I_[0] = P2I
                    STR_[0] = CSSR[KFLAG-1]
                    S1R_[0] = S1R_[0]*STR_[0]
                    S1I_[0] = S1I_[0]*STR_[0]
                    S2R_[0] = S2R_[0]*STR_[0]
                    S2I_[0] = S2I_[0]*STR_[0]
                    P1R = CSRR[KFLAG-1]
            else: I = _r8.start + len(_r8)*_r8.step
            return
        if _p1 == 261:
            HELIM = 0.5*ELIM
            ELM = exp(-ELIM)
            CELMR = ELM
            ASCLE = BRY[0]
            ZDR = ZR
            ZDI = ZI
            IC = -1
            J = 2
            _r9 = range(1, INU + 1)
            for I in _r9:
                _p10 = 0
                while True:
                    if _p10 == 0:
                        STR_[0] = S2R_[0]
                        STI_[0] = S2I_[0]
                        S2R_[0] = STR_[0]*CKR - STI_[0]*CKI + S1R_[0]
                        S2I_[0] = STI_[0]*CKR + STR_[0]*CKI + S1I_[0]
                        S1R_[0] = STR_[0]
                        S1I_[0] = STI_[0]
                        CKR = CKR + RZR
                        CKI = CKI + RZI
                        AS = zabs((S2R_, 0), (S2I_, 0))
                        ALAS = log(AS)
                        P2R = -ZDR + ALAS
                        if not P2R < -ELIM:
                            zlog((S2R_, 0), (S2I_, 0), (STR_, 0), (STI_, 0), (IDUM_, 0))
                            P2R = -ZDR + STR_[0]
                            P2I = -ZDI + STI_[0]
                            P2M = exp(P2R)/TOL
                            P1R = P2M*cos(P2I)
                            P1I = P2M*sin(P2I)
                            zuchk(([P1R], 0), ([P1I], 0), (NW_, 0), ([ASCLE], 0), _TOL)
                            if NW_[0] != 0:
                                _p10 = 263
                                continue
                            J = 3 - J
                            CYR[J-1] = P1R
                            CYI[J-1] = P1I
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
                            ZDR = ZDR - ELIM
                            S1R_[0] = S1R_[0]*CELMR
                            S1I_[0] = S1I_[0]*CELMR
                            S2R_[0] = S2R_[0]*CELMR
                            S2I_[0] = S2I_[0]*CELMR
                    break
                if _j in (262,):
                    _j = 0; continue
                if _j: break
            else: I = _r9.start + len(_r9)*_r9.step
            if _j:
                _j = 0; continue
            if N != 1:
                _p1 = 270
                continue
            S1R_[0] = S2R_[0]
            S1I_[0] = S2I_[0]
            _p1 = 270
            continue
        if _p1 == 264:
            KFLAG = 1
            INUB = I + 1
            S2R_[0] = CYR[J-1]
            S2I_[0] = CYI[J-1]
            J = 3 - J
            S1R_[0] = CYR[J-1]
            S1I_[0] = CYI[J-1]
            if INUB <= INU:
                _p1 = 225
                continue
            if N != 1:
                _p1 = 240
                continue
            S1R_[0] = S2R_[0]
            S1I_[0] = S2I_[0]
            _p1 = 240
            continue
        if _p1 == 270:
            YR_[oYR+1] = S1R_[0]
            YI_[oYI+1] = S1I_[0]
            if N != 1:
                YR_[oYR+2] = S2R_[0]
                YI_[oYI+2] = S2I_[0]
            ASCLE = BRY[0]
            zkscl(([ZDR], 0), ([ZDI], 0), _FNU, _N, _YR, _YI, _NZ, ([RZR], 0), ([RZI], 0), ([ASCLE], 0), _TOL, _ELIM)
            INU = N - NZ_[oNZ]
            if INU <= 0:
                return
            KK = NZ_[oNZ] + 1
            S1R_[0] = YR_[oYR+KK]
            S1I_[0] = YI_[oYI+KK]
            YR_[oYR+KK] = S1R_[0]*CSRR[0]
            YI_[oYI+KK] = S1I_[0]*CSRR[0]
            if INU == 1:
                return
            KK = NZ_[oNZ] + 2
            S2R_[0] = YR_[oYR+KK]
            S2I_[0] = YI_[oYI+KK]
            YR_[oYR+KK] = S2R_[0]*CSRR[0]
            YI_[oYI+KK] = S2I_[0]*CSRR[0]
            if INU == 2:
                return
            T2 = FNU + (KK - 1)
            CKR = T2*RZR
            CKI = T2*RZI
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
            S1R_[0] = COEFR_[0]
            S1I_[0] = COEFI_[0]
            S2R_[0] = COEFR_[0]
            S2I_[0] = COEFI_[0]
            _p1 = 210
            continue
        break
