from .._rt import _imod, _sign, cos, exp, log, sin
from .cairy import cairy
from .cs1s2 import cs1s2
from .cuchk import cuchk
from .cunhj import cunhj
from .r1mach import r1mach

CI = complex(0.0, 1.0)
CONE = complex(1.0, 0.0)
CR1 = complex(1.0, 1.7320508075688772)
CR2 = complex(-0.5, -0.8660254037844386)
CZERO = complex(0.0, 0.0)
AIC = 1.2655121234846454
HPI = 1.5707963267948966
PI = 3.141592653589793
CIP = [complex(1.0, 0.0), complex(0.0, -1.0), complex(-1.0, 0.0), complex(0.0, 1.0)]

def cunk2(_Z, _FNU, _KODE, _MR, _N, _Y, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    AI_ = [complex(0.0, 0.0)]
    C1_ = [complex(0.0, 0.0)]
    C2_ = [complex(0.0, 0.0)]
    DAI_ = [complex(0.0, 0.0)]
    S1_ = [complex(0.0, 0.0)]
    S2_ = [complex(0.0, 0.0)]
    PHID_ = [complex(0.0, 0.0)]
    ARGD_ = [complex(0.0, 0.0)]
    ZETA1D_ = [complex(0.0, 0.0)]
    ZETA2D_ = [complex(0.0, 0.0)]
    ASUMD_ = [complex(0.0, 0.0)]
    BSUMD_ = [complex(0.0, 0.0)]
    IUF_ = [0]
    NAI_ = [0]
    NDAI_ = [0]
    NW_ = [0]
    IDUM_ = [0]
    CFN = CK = CRSC = CS = CSCL = CSGN = CSPN = RZ = ZB = ZN = ZR = complex(0.0, 0.0)
    AARG = ANG = APHI = ASC = ASCLE = CAR = CPN = C2I = C2M = C2R = FMR = FN = 0.0
    FNF = RS1 = SAR = SGN = SPN = X = YY = 0.0
    I = IB = IFLAG = IFN = IL = IN = INU = K = KDFLG = KFLAG = KK = J = 0
    IPARD = IC = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    ARG = [complex(0.0, 0.0), complex(0.0, 0.0)]
    ASUM = [complex(0.0, 0.0), complex(0.0, 0.0)]
    BSUM = [complex(0.0, 0.0), complex(0.0, 0.0)]
    CSR = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CSS = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
    PHI = [complex(0.0, 0.0), complex(0.0, 0.0)]
    ZETA1 = [complex(0.0, 0.0), complex(0.0, 0.0)]
    ZETA2 = [complex(0.0, 0.0), complex(0.0, 0.0)]
    BRY = [0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            KDFLG = 1
            NZ_[oNZ] = 0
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
            X = Z.real
            ZR = Z
            if X < 0.0:
                ZR = -Z
            YY = ZR.imag
            ZN = -(ZR*CI)
            ZB = ZR
            INU = int(FNU)
            FNF = FNU - INU
            ANG = -(HPI*FNF)
            CAR = cos(ANG)
            SAR = sin(ANG)
            CPN = -(HPI*CAR)
            SPN = -(HPI*SAR)
            C2_[0] = complex(-SPN, CPN)
            KK = _imod(INU, 4) + 1
            CS = CR1*C2_[0]*CIP[KK-1]
            if not YY > 0.0:
                ZN = (-ZN).conjugate()
                ZB = ZB.conjugate()
            J = 2
            _r2 = range(1, N + 1)
            for I in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        J = 3 - J
                        FN = FNU + (I - 1)
                        cunhj(([ZN], 0), ([FN], 0), ([0], 0), _TOL, (PHI, J-1), (ARG, J-1), (ZETA1, J-1), (ZETA2, J-1), (ASUM, J-1), (BSUM, J-1))
                        if KODE != 1:
                            CFN = complex(FN, 0.0)
                            S1_[0] = ZETA1[J-1] - CFN*(CFN/(ZB + ZETA2[J-1]))
                        else:
                            S1_[0] = ZETA1[J-1] - ZETA2[J-1]
                        RS1 = S1_[0].real
                        if not abs(RS1) > ELIM:
                            _p4 = 0
                            while True:
                                if _p4 == 0:
                                    if KDFLG == 1:
                                        KFLAG = 2
                                    if not abs(RS1) < ALIM:
                                        APHI = abs(PHI[J-1])
                                        AARG = abs(ARG[J-1])
                                        RS1 = RS1 + log(APHI) - 0.25*log(AARG) - AIC
                                        if abs(RS1) > ELIM:
                                            _p3 = 60
                                            _j = 60
                                            break
                                        if KDFLG == 1:
                                            KFLAG = 1
                                        if RS1 < 0.0:
                                            _p4 = 40
                                            continue
                                        if KDFLG == 1:
                                            KFLAG = 3
                                    _p4 = 40
                                if _p4 == 40:
                                    C2_[0] = ARG[J-1]*CR2
                                    cairy((C2_, 0), ([0], 0), ([2], 0), (AI_, 0), (NAI_, 0), (IDUM_, 0))
                                    cairy((C2_, 0), ([1], 0), ([2], 0), (DAI_, 0), (NDAI_, 0), (IDUM_, 0))
                                    S2_[0] = CS*PHI[J-1]*(AI_[0]*ASUM[J-1] + CR2*DAI_[0]*BSUM[J-1])
                                    C2R = S1_[0].real
                                    C2I = S1_[0].imag
                                    C2M = exp(C2R)*CSS[KFLAG-1].real
                                    S1_[0] = complex(C2M, 0.0)*complex(cos(C2I), sin(C2I))
                                    S2_[0] = S2_[0]*S1_[0]
                                    if KFLAG == 1:
                                        cuchk((S2_, 0), (NW_, 0), (BRY, 0), _TOL)
                                        if NW_[0] != 0:
                                            _p3 = 60
                                            _j = 60
                                            break
                                    if YY <= 0.0:
                                        S2_[0] = S2_[0].conjugate()
                                    CY[KDFLG-1] = S2_[0]
                                    Y_[oY+I] = S2_[0]*CSR[KFLAG-1]
                                    CS = -(CI*CS)
                                    if KDFLG == 2:
                                        _p1 = 75
                                        _j = 75
                                        break
                                    KDFLG = 2
                                    _j = 70
                                    break
                                break
                            if _j in (60,):
                                _j = 0; continue
                            if _j: break
                        _p3 = 60
                    if _p3 == 60:
                        if RS1 > 0.0:
                            NZ_[oNZ] = -1
                            return
                        if X < 0.0:
                            NZ_[oNZ] = -1
                            return
                        KDFLG = 1
                        Y_[oY+I] = CZERO
                        CS = -(CI*CS)
                        NZ_[oNZ] = NZ_[oNZ] + 1
                        if I != 1:
                            if Y_[oY+I-1] == CZERO:
                                _j = 70
                                break
                            Y_[oY+I-1] = CZERO
                            NZ_[oNZ] = NZ_[oNZ] + 1
                    break
                if _j in (70,):
                    _j = 0; continue
                if _j: break
            else: I = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            I = N
            _p1 = 75
        if _p1 == 75:
            RZ = complex(2.0, 0.0)/ZR
            CK = complex(FN, 0.0)*RZ
            IB = I + 1
            if not N < IB:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        FN = FNU + (N - 1)
                        IPARD = 1
                        if MR != 0:
                            IPARD = 0
                        cunhj(([ZN], 0), ([FN], 0), ([IPARD], 0), _TOL, (PHID_, 0), (ARGD_, 0), (ZETA1D_, 0), (ZETA2D_, 0), (ASUMD_, 0), (BSUMD_, 0))
                        if KODE != 1:
                            CFN = complex(FN, 0.0)
                            S1_[0] = ZETA1D_[0] - CFN*(CFN/(ZB + ZETA2D_[0]))
                        else:
                            S1_[0] = ZETA1D_[0] - ZETA2D_[0]
                        RS1 = S1_[0].real
                        if not abs(RS1) > ELIM:
                            if abs(RS1) < ALIM:
                                _p5 = 100
                                continue
                            APHI = abs(PHID_[0])
                            AARG = abs(ARGD_[0])
                            RS1 = RS1 + log(APHI) - 0.25*log(AARG) - AIC
                            if abs(RS1) < ELIM:
                                _p5 = 100
                                continue
                        if RS1 > 0.0:
                            NZ_[oNZ] = -1
                            return
                        if X < 0.0:
                            NZ_[oNZ] = -1
                            return
                        NZ_[oNZ] = N
                        _r6 = range(1, N + 1)
                        for I in _r6:
                            Y_[oY+I] = CZERO
                        else: I = _r6.start + len(_r6)*_r6.step
                        return
                    if _p5 == 100:
                        S1_[0] = CY[0]
                        S2_[0] = CY[1]
                        C1_[0] = CSR[KFLAG-1]
                        ASCLE = BRY[KFLAG-1]
                        _r7 = range(IB, N + 1)
                        for I in _r7:
                            C2_[0] = S2_[0]
                            S2_[0] = CK*S2_[0] + S1_[0]
                            S1_[0] = C2_[0]
                            CK = CK + RZ
                            C2_[0] = S2_[0]*C1_[0]
                            Y_[oY+I] = C2_[0]
                            if not KFLAG >= 3:
                                C2R = C2_[0].real
                                C2I = C2_[0].imag
                                C2R = abs(C2R)
                                C2I = abs(C2I)
                                C2M = max(C2R, C2I)
                                if C2M <= ASCLE:
                                    continue
                                KFLAG = KFLAG + 1
                                ASCLE = BRY[KFLAG-1]
                                S1_[0] = S1_[0]*C1_[0]
                                S2_[0] = C2_[0]
                                S1_[0] = S1_[0]*CSS[KFLAG-1]
                                S2_[0] = S2_[0]*CSS[KFLAG-1]
                                C1_[0] = CSR[KFLAG-1]
                        else: I = _r7.start + len(_r7)*_r7.step
                    break
            if MR == 0:
                return
            NZ_[oNZ] = 0
            FMR = float(MR)
            SGN = -_sign(PI, FMR)
            CSGN = complex(0.0, SGN)
            if YY <= 0.0:
                CSGN = CSGN.conjugate()
            IFN = INU + N - 1
            ANG = FNF*SGN
            CPN = cos(ANG)
            SPN = sin(ANG)
            CSPN = complex(CPN, SPN)
            if _imod(IFN, 2) == 1:
                CSPN = -CSPN
            CS = complex(CAR, -SAR)*CSGN
            IN = _imod(IFN, 4) + 1
            C2_[0] = CIP[IN-1]
            CS = CS*C2_[0].conjugate()
            ASC = BRY[0]
            KK = N
            KDFLG = 1
            IB = IB - 1
            IC = IB - 1
            IUF_[0] = 0
            _r8 = range(1, N + 1)
            for K in _r8:
                _p9 = 0
                while True:
                    if _p9 == 0:
                        FN = FNU + (KK - 1)
                        if N > 2:
                            _p9 = 180
                            continue
                        _p9 = 175
                    if _p9 == 175:
                        PHID_[0] = PHI[J-1]
                        ARGD_[0] = ARG[J-1]
                        ZETA1D_[0] = ZETA1[J-1]
                        ZETA2D_[0] = ZETA2[J-1]
                        ASUMD_[0] = ASUM[J-1]
                        BSUMD_[0] = BSUM[J-1]
                        J = 3 - J
                        _p9 = 190
                        continue
                    if _p9 == 180:
                        if not (KK == N and IB < N):
                            if KK == IB or KK == IC:
                                _p9 = 175
                                continue
                            cunhj(([ZN], 0), ([FN], 0), ([0], 0), _TOL, (PHID_, 0), (ARGD_, 0), (ZETA1D_, 0), (ZETA2D_, 0), (ASUMD_, 0), (BSUMD_, 0))
                        _p9 = 190
                    if _p9 == 190:
                        if KODE != 1:
                            CFN = complex(FN, 0.0)
                            S1_[0] = -ZETA1D_[0] + CFN*(CFN/(ZB + ZETA2D_[0]))
                        else:
                            S1_[0] = -ZETA1D_[0] + ZETA2D_[0]
                        RS1 = S1_[0].real
                        if abs(RS1) > ELIM:
                            _p9 = 260
                            continue
                        if KDFLG == 1:
                            IFLAG = 2
                        if not abs(RS1) < ALIM:
                            APHI = abs(PHID_[0])
                            AARG = abs(ARGD_[0])
                            RS1 = RS1 + log(APHI) - 0.25*log(AARG) - AIC
                            if abs(RS1) > ELIM:
                                _p9 = 260
                                continue
                            if KDFLG == 1:
                                IFLAG = 1
                            if RS1 < 0.0:
                                _p9 = 220
                                continue
                            if KDFLG == 1:
                                IFLAG = 3
                        _p9 = 220
                    if _p9 == 220:
                        cairy((ARGD_, 0), ([0], 0), ([2], 0), (AI_, 0), (NAI_, 0), (IDUM_, 0))
                        cairy((ARGD_, 0), ([1], 0), ([2], 0), (DAI_, 0), (NDAI_, 0), (IDUM_, 0))
                        S2_[0] = CS*PHID_[0]*(AI_[0]*ASUMD_[0] + DAI_[0]*BSUMD_[0])
                        C2R = S1_[0].real
                        C2I = S1_[0].imag
                        C2M = exp(C2R)*CSS[IFLAG-1].real
                        S1_[0] = complex(C2M, 0.0)*complex(cos(C2I), sin(C2I))
                        S2_[0] = S2_[0]*S1_[0]
                        if IFLAG == 1:
                            cuchk((S2_, 0), (NW_, 0), (BRY, 0), _TOL)
                            if NW_[0] != 0:
                                S2_[0] = complex(0.0, 0.0)
                        _p9 = 230
                    if _p9 == 230:
                        if YY <= 0.0:
                            S2_[0] = S2_[0].conjugate()
                        CY[KDFLG-1] = S2_[0]
                        C2_[0] = S2_[0]
                        S2_[0] = S2_[0]*CSR[IFLAG-1]
                        S1_[0] = Y_[oY+KK]
                        if KODE != 1:
                            cs1s2(([ZR], 0), (S1_, 0), (S2_, 0), (NW_, 0), ([ASC], 0), _ALIM, (IUF_, 0))
                            NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                        Y_[oY+KK] = S1_[0]*CSPN + S2_[0]
                        KK = KK - 1
                        CSPN = -CSPN
                        CS = -(CS*CI)
                        if C2_[0] == CZERO:
                            KDFLG = 1
                            _j = 270
                            break
                        if KDFLG == 2:
                            _p1 = 275
                            _j = 275
                            break
                        KDFLG = 2
                        _j = 270
                        break
                    if _p9 == 260:
                        if RS1 > 0.0:
                            NZ_[oNZ] = -1
                            return
                        S2_[0] = CZERO
                        _p9 = 230
                        continue
                    break
                if _j in (270,):
                    _j = 0; continue
                if _j: break
            else: K = _r8.start + len(_r8)*_r8.step
            if _j:
                _j = 0; continue
            K = N
            _p1 = 275
        if _p1 == 275:
            IL = N - K
            if IL == 0:
                return
            S1_[0] = CY[0]
            S2_[0] = CY[1]
            CS = CSR[IFLAG-1]
            ASCLE = BRY[IFLAG-1]
            FN = float(INU + IL)
            _r10 = range(1, IL + 1)
            for I in _r10:
                C2_[0] = S2_[0]
                S2_[0] = S1_[0] + complex(FN + FNF, 0.0)*RZ*S2_[0]
                S1_[0] = C2_[0]
                FN = FN - 1.0
                C2_[0] = S2_[0]*CS
                CK = C2_[0]
                C1_[0] = Y_[oY+KK]
                if KODE != 1:
                    cs1s2(([ZR], 0), (C1_, 0), (C2_, 0), (NW_, 0), ([ASC], 0), _ALIM, (IUF_, 0))
                    NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                Y_[oY+KK] = C1_[0]*CSPN + C2_[0]
                KK = KK - 1
                CSPN = -CSPN
                if not IFLAG >= 3:
                    C2R = CK.real
                    C2I = CK.imag
                    C2R = abs(C2R)
                    C2I = abs(C2I)
                    C2M = max(C2R, C2I)
                    if C2M <= ASCLE:
                        continue
                    IFLAG = IFLAG + 1
                    ASCLE = BRY[IFLAG-1]
                    S1_[0] = S1_[0]*CS
                    S2_[0] = CK
                    S1_[0] = S1_[0]*CSS[IFLAG-1]
                    S2_[0] = S2_[0]*CSS[IFLAG-1]
                    CS = CSR[IFLAG-1]
            else: I = _r10.start + len(_r10)*_r10.step
            return
        break
