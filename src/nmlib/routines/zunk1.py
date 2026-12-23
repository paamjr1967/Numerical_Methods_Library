from .._rt import _imod, _sign, cos, exp, log, sin
from .d1mach import d1mach
from .zabs import zabs
from .zs1s2 import zs1s2
from .zuchk import zuchk
from .zunik import zunik

CONER = 1.0
PI = 3.141592653589793
ZEROI = 0.0
ZEROR = 0.0

def zunk1(_ZR, _ZI, _FNU, _KODE, _MR, _N, _YR, _YI, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    C1I_ = [0.0]
    C1R_ = [0.0]
    C2I_ = [0.0]
    C2R_ = [0.0]
    PHIDI_ = [0.0]
    PHIDR_ = [0.0]
    SUMDI_ = [0.0]
    SUMDR_ = [0.0]
    S1I_ = [0.0]
    S1R_ = [0.0]
    S2I_ = [0.0]
    S2R_ = [0.0]
    ZET1DI_ = [0.0]
    ZET1DR_ = [0.0]
    ZET2DI_ = [0.0]
    ZET2DR_ = [0.0]
    IUF_ = [0]
    NW_ = [0]
    INITD_ = [0]
    ANG = APHI = ASC = ASCLE = CKI = CKR = CRSC = CSCL = CSGNI = CSPNI = CSPNR = CSR = 0.0
    C2M = FMR = FN = FNF = RAST = RAZR = RS1 = RZI = RZR = SGN = STI = STR = 0.0
    ZRI = ZRR = 0.0
    I = IB = IFLAG = IFN = IL = INU = K = KDFLG = KFLAG = KK = IC = IPARD = 0
    J = M = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    BRY = [0.0, 0.0, 0.0]
    CSRR = [0.0, 0.0, 0.0]
    CSSR = [0.0, 0.0, 0.0]
    CWRKI = [0.0]*48
    CWRKR = [0.0]*48
    CYI = [0.0, 0.0]
    CYR = [0.0, 0.0]
    PHII = [0.0, 0.0]
    PHIR = [0.0, 0.0]
    SUMI = [0.0, 0.0]
    SUMR = [0.0, 0.0]
    ZETA1I = [0.0, 0.0]
    ZETA1R = [0.0, 0.0]
    ZETA2I = [0.0, 0.0]
    ZETA2R = [0.0, 0.0]
    INIT = [0, 0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            KDFLG = 1
            NZ_[oNZ] = 0
            CSCL = 1.0/TOL
            CRSC = TOL
            CSSR[0] = CSCL
            CSSR[1] = CONER
            CSSR[2] = CRSC
            CSRR[0] = CRSC
            CSRR[1] = CONER
            CSRR[2] = CSCL
            BRY[0] = 1000.0*d1mach(([1], 0))/TOL
            BRY[1] = 1.0/BRY[0]
            BRY[2] = d1mach(([2], 0))
            ZRR = ZR
            ZRI = ZI
            if not ZR >= 0.0:
                ZRR = -ZR
                ZRI = -ZI
            J = 2
            _r2 = range(1, N + 1)
            for I in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        J = 3 - J
                        FN = FNU + (I - 1)
                        INIT[J-1] = 0
                        zunik(([ZRR], 0), ([ZRI], 0), ([FN], 0), ([2], 0), ([0], 0), _TOL, (INIT, J-1), (PHIR, J-1), (PHII, J-1), (ZETA1R, J-1), (ZETA1I, J-1), (ZETA2R, J-1), (ZETA2I, J-1), (SUMR, J-1), (SUMI, J-1), (CWRKR, J*16-16), (CWRKI, J*16-16))
                        if KODE != 1:
                            STR = ZRR + ZETA2R[J-1]
                            STI = ZRI + ZETA2I[J-1]
                            RAST = FN/zabs(([STR], 0), ([STI], 0))
                            STR = STR*RAST*RAST
                            STI = -(STI*RAST*RAST)
                            S1R_[0] = ZETA1R[J-1] - STR
                            S1I_[0] = ZETA1I[J-1] - STI
                        else:
                            S1R_[0] = ZETA1R[J-1] - ZETA2R[J-1]
                            S1I_[0] = ZETA1I[J-1] - ZETA2I[J-1]
                        RS1 = S1R_[0]
                        if not abs(RS1) > ELIM:
                            _p4 = 0
                            while True:
                                if _p4 == 0:
                                    if KDFLG == 1:
                                        KFLAG = 2
                                    if not abs(RS1) < ALIM:
                                        APHI = zabs((PHIR, J-1), (PHII, J-1))
                                        RS1 = RS1 + log(APHI)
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
                                    S2R_[0] = PHIR[J-1]*SUMR[J-1] - PHII[J-1]*SUMI[J-1]
                                    S2I_[0] = PHIR[J-1]*SUMI[J-1] + PHII[J-1]*SUMR[J-1]
                                    STR = exp(S1R_[0])*CSSR[KFLAG-1]
                                    S1R_[0] = STR*cos(S1I_[0])
                                    S1I_[0] = STR*sin(S1I_[0])
                                    STR = S2R_[0]*S1R_[0] - S2I_[0]*S1I_[0]
                                    S2I_[0] = S1R_[0]*S2I_[0] + S2R_[0]*S1I_[0]
                                    S2R_[0] = STR
                                    if KFLAG == 1:
                                        zuchk((S2R_, 0), (S2I_, 0), (NW_, 0), (BRY, 0), _TOL)
                                        if NW_[0] != 0:
                                            _p3 = 60
                                            _j = 60
                                            break
                                    CYR[KDFLG-1] = S2R_[0]
                                    CYI[KDFLG-1] = S2I_[0]
                                    YR_[oYR+I] = S2R_[0]*CSRR[KFLAG-1]
                                    YI_[oYI+I] = S2I_[0]*CSRR[KFLAG-1]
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
                        if ZR < 0.0:
                            NZ_[oNZ] = -1
                            return
                        KDFLG = 1
                        YR_[oYR+I] = ZEROR
                        YI_[oYI+I] = ZEROI
                        NZ_[oNZ] = NZ_[oNZ] + 1
                        if I != 1:
                            if YR_[oYR+I-1] == ZEROR and YI_[oYI+I-1] == ZEROI:
                                _j = 70
                                break
                            YR_[oYR+I-1] = ZEROR
                            YI_[oYI+I-1] = ZEROI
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
            RAZR = 1.0/zabs(([ZRR], 0), ([ZRI], 0))
            STR = ZRR*RAZR
            STI = -(ZRI*RAZR)
            RZR = (STR + STR)*RAZR
            RZI = (STI + STI)*RAZR
            CKR = FN*RZR
            CKI = FN*RZI
            IB = I + 1
            if not N < IB:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        FN = FNU + (N - 1)
                        IPARD = 1
                        if MR != 0:
                            IPARD = 0
                        INITD_[0] = 0
                        zunik(([ZRR], 0), ([ZRI], 0), ([FN], 0), ([2], 0), ([IPARD], 0), _TOL, (INITD_, 0), (PHIDR_, 0), (PHIDI_, 0), (ZET1DR_, 0), (ZET1DI_, 0), (ZET2DR_, 0), (ZET2DI_, 0), (SUMDR_, 0), (SUMDI_, 0), (CWRKR, 32), (CWRKI, 32))
                        if KODE != 1:
                            STR = ZRR + ZET2DR_[0]
                            STI = ZRI + ZET2DI_[0]
                            RAST = FN/zabs(([STR], 0), ([STI], 0))
                            STR = STR*RAST*RAST
                            STI = -(STI*RAST*RAST)
                            S1R_[0] = ZET1DR_[0] - STR
                            S1I_[0] = ZET1DI_[0] - STI
                        else:
                            S1R_[0] = ZET1DR_[0] - ZET2DR_[0]
                            S1I_[0] = ZET1DI_[0] - ZET2DI_[0]
                        RS1 = S1R_[0]
                        if not abs(RS1) > ELIM:
                            if abs(RS1) < ALIM:
                                _p5 = 100
                                continue
                            APHI = zabs((PHIDR_, 0), (PHIDI_, 0))
                            RS1 = RS1 + log(APHI)
                            if abs(RS1) < ELIM:
                                _p5 = 100
                                continue
                        if abs(RS1) > 0.0:
                            NZ_[oNZ] = -1
                            return
                        if ZR < 0.0:
                            NZ_[oNZ] = -1
                            return
                        NZ_[oNZ] = N
                        _r6 = range(1, N + 1)
                        for I in _r6:
                            YR_[oYR+I] = ZEROR
                            YI_[oYI+I] = ZEROI
                        else: I = _r6.start + len(_r6)*_r6.step
                        return
                    if _p5 == 100:
                        S1R_[0] = CYR[0]
                        S1I_[0] = CYI[0]
                        S2R_[0] = CYR[1]
                        S2I_[0] = CYI[1]
                        C1R_[0] = CSRR[KFLAG-1]
                        ASCLE = BRY[KFLAG-1]
                        _r7 = range(IB, N + 1)
                        for I in _r7:
                            C2R_[0] = S2R_[0]
                            C2I_[0] = S2I_[0]
                            S2R_[0] = CKR*C2R_[0] - CKI*C2I_[0] + S1R_[0]
                            S2I_[0] = CKR*C2I_[0] + CKI*C2R_[0] + S1I_[0]
                            S1R_[0] = C2R_[0]
                            S1I_[0] = C2I_[0]
                            CKR = CKR + RZR
                            CKI = CKI + RZI
                            C2R_[0] = S2R_[0]*C1R_[0]
                            C2I_[0] = S2I_[0]*C1R_[0]
                            YR_[oYR+I] = C2R_[0]
                            YI_[oYI+I] = C2I_[0]
                            if not KFLAG >= 3:
                                STR = abs(C2R_[0])
                                STI = abs(C2I_[0])
                                C2M = max(STR, STI)
                                if C2M <= ASCLE:
                                    continue
                                KFLAG = KFLAG + 1
                                ASCLE = BRY[KFLAG-1]
                                S1R_[0] = S1R_[0]*C1R_[0]
                                S1I_[0] = S1I_[0]*C1R_[0]
                                S2R_[0] = C2R_[0]
                                S2I_[0] = C2I_[0]
                                S1R_[0] = S1R_[0]*CSSR[KFLAG-1]
                                S1I_[0] = S1I_[0]*CSSR[KFLAG-1]
                                S2R_[0] = S2R_[0]*CSSR[KFLAG-1]
                                S2I_[0] = S2I_[0]*CSSR[KFLAG-1]
                                C1R_[0] = CSRR[KFLAG-1]
                        else: I = _r7.start + len(_r7)*_r7.step
                    break
            if MR == 0:
                return
            NZ_[oNZ] = 0
            FMR = float(MR)
            SGN = -_sign(PI, FMR)
            CSGNI = SGN
            INU = int(FNU)
            FNF = FNU - INU
            IFN = INU + N - 1
            ANG = FNF*SGN
            CSPNR = cos(ANG)
            CSPNI = sin(ANG)
            if _imod(IFN, 2) != 0:
                CSPNR = -CSPNR
                CSPNI = -CSPNI
            ASC = BRY[0]
            IUF_[0] = 0
            KK = N
            KDFLG = 1
            IB = IB - 1
            IC = IB - 1
            _r8 = range(1, N + 1)
            for K in _r8:
                _p9 = 0
                while True:
                    if _p9 == 0:
                        FN = FNU + (KK - 1)
                        M = 3
                        if N > 2:
                            _p9 = 175
                            continue
                        _p9 = 172
                    if _p9 == 172:
                        INITD_[0] = INIT[J-1]
                        PHIDR_[0] = PHIR[J-1]
                        PHIDI_[0] = PHII[J-1]
                        ZET1DR_[0] = ZETA1R[J-1]
                        ZET1DI_[0] = ZETA1I[J-1]
                        ZET2DR_[0] = ZETA2R[J-1]
                        ZET2DI_[0] = ZETA2I[J-1]
                        SUMDR_[0] = SUMR[J-1]
                        SUMDI_[0] = SUMI[J-1]
                        M = J
                        J = 3 - J
                        _p9 = 180
                        continue
                    if _p9 == 175:
                        if not (KK == N and IB < N):
                            if KK == IB or KK == IC:
                                _p9 = 172
                                continue
                            INITD_[0] = 0
                        _p9 = 180
                    if _p9 == 180:
                        zunik(([ZRR], 0), ([ZRI], 0), ([FN], 0), ([1], 0), ([0], 0), _TOL, (INITD_, 0), (PHIDR_, 0), (PHIDI_, 0), (ZET1DR_, 0), (ZET1DI_, 0), (ZET2DR_, 0), (ZET2DI_, 0), (SUMDR_, 0), (SUMDI_, 0), (CWRKR, M*16-16), (CWRKI, M*16-16))
                        if KODE != 1:
                            STR = ZRR + ZET2DR_[0]
                            STI = ZRI + ZET2DI_[0]
                            RAST = FN/zabs(([STR], 0), ([STI], 0))
                            STR = STR*RAST*RAST
                            STI = -(STI*RAST*RAST)
                            S1R_[0] = -ZET1DR_[0] + STR
                            S1I_[0] = -ZET1DI_[0] + STI
                        else:
                            S1R_[0] = -ZET1DR_[0] + ZET2DR_[0]
                            S1I_[0] = -ZET1DI_[0] + ZET2DI_[0]
                        RS1 = S1R_[0]
                        if abs(RS1) > ELIM:
                            _p9 = 260
                            continue
                        if KDFLG == 1:
                            IFLAG = 2
                        if not abs(RS1) < ALIM:
                            APHI = zabs((PHIDR_, 0), (PHIDI_, 0))
                            RS1 = RS1 + log(APHI)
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
                        STR = PHIDR_[0]*SUMDR_[0] - PHIDI_[0]*SUMDI_[0]
                        STI = PHIDR_[0]*SUMDI_[0] + PHIDI_[0]*SUMDR_[0]
                        S2R_[0] = -(CSGNI*STI)
                        S2I_[0] = CSGNI*STR
                        STR = exp(S1R_[0])*CSSR[IFLAG-1]
                        S1R_[0] = STR*cos(S1I_[0])
                        S1I_[0] = STR*sin(S1I_[0])
                        STR = S2R_[0]*S1R_[0] - S2I_[0]*S1I_[0]
                        S2I_[0] = S2R_[0]*S1I_[0] + S2I_[0]*S1R_[0]
                        S2R_[0] = STR
                        if IFLAG == 1:
                            zuchk((S2R_, 0), (S2I_, 0), (NW_, 0), (BRY, 0), _TOL)
                            if NW_[0] == 0:
                                _p9 = 230
                                continue
                            S2R_[0] = ZEROR
                            S2I_[0] = ZEROI
                        _p9 = 230
                    if _p9 == 230:
                        CYR[KDFLG-1] = S2R_[0]
                        CYI[KDFLG-1] = S2I_[0]
                        C2R_[0] = S2R_[0]
                        C2I_[0] = S2I_[0]
                        S2R_[0] = S2R_[0]*CSRR[IFLAG-1]
                        S2I_[0] = S2I_[0]*CSRR[IFLAG-1]
                        S1R_[0] = YR_[oYR+KK]
                        S1I_[0] = YI_[oYI+KK]
                        if KODE != 1:
                            zs1s2(([ZRR], 0), ([ZRI], 0), (S1R_, 0), (S1I_, 0), (S2R_, 0), (S2I_, 0), (NW_, 0), ([ASC], 0), _ALIM, (IUF_, 0))
                            NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                        YR_[oYR+KK] = S1R_[0]*CSPNR - S1I_[0]*CSPNI + S2R_[0]
                        YI_[oYI+KK] = CSPNR*S1I_[0] + CSPNI*S1R_[0] + S2I_[0]
                        KK = KK - 1
                        CSPNR = -CSPNR
                        CSPNI = -CSPNI
                        if not (C2R_[0] != 0.0 or C2I_[0] != 0.0):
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
                        S2R_[0] = ZEROR
                        S2I_[0] = ZEROI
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
            S1R_[0] = CYR[0]
            S1I_[0] = CYI[0]
            S2R_[0] = CYR[1]
            S2I_[0] = CYI[1]
            CSR = CSRR[IFLAG-1]
            ASCLE = BRY[IFLAG-1]
            FN = float(INU + IL)
            _r10 = range(1, IL + 1)
            for I in _r10:
                C2R_[0] = S2R_[0]
                C2I_[0] = S2I_[0]
                S2R_[0] = S1R_[0] + (FN + FNF)*(RZR*C2R_[0] - RZI*C2I_[0])
                S2I_[0] = S1I_[0] + (FN + FNF)*(RZR*C2I_[0] + RZI*C2R_[0])
                S1R_[0] = C2R_[0]
                S1I_[0] = C2I_[0]
                FN = FN - 1.0
                C2R_[0] = S2R_[0]*CSR
                C2I_[0] = S2I_[0]*CSR
                CKR = C2R_[0]
                CKI = C2I_[0]
                C1R_[0] = YR_[oYR+KK]
                C1I_[0] = YI_[oYI+KK]
                if KODE != 1:
                    zs1s2(([ZRR], 0), ([ZRI], 0), (C1R_, 0), (C1I_, 0), (C2R_, 0), (C2I_, 0), (NW_, 0), ([ASC], 0), _ALIM, (IUF_, 0))
                    NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                YR_[oYR+KK] = C1R_[0]*CSPNR - C1I_[0]*CSPNI + C2R_[0]
                YI_[oYI+KK] = C1R_[0]*CSPNI + C1I_[0]*CSPNR + C2I_[0]
                KK = KK - 1
                CSPNR = -CSPNR
                CSPNI = -CSPNI
                if not IFLAG >= 3:
                    C2R_[0] = abs(CKR)
                    C2I_[0] = abs(CKI)
                    C2M = max(C2R_[0], C2I_[0])
                    if C2M <= ASCLE:
                        continue
                    IFLAG = IFLAG + 1
                    ASCLE = BRY[IFLAG-1]
                    S1R_[0] = S1R_[0]*CSR
                    S1I_[0] = S1I_[0]*CSR
                    S2R_[0] = CKR
                    S2I_[0] = CKI
                    S1R_[0] = S1R_[0]*CSSR[IFLAG-1]
                    S1I_[0] = S1I_[0]*CSSR[IFLAG-1]
                    S2R_[0] = S2R_[0]*CSSR[IFLAG-1]
                    S2I_[0] = S2I_[0]*CSSR[IFLAG-1]
                    CSR = CSRR[IFLAG-1]
            else: I = _r10.start + len(_r10)*_r10.step
            return
        break
