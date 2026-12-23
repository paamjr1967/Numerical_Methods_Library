from .._rt import cos, exp, log, sin
from .d1mach import d1mach
from .zabs import zabs
from .zuchk import zuchk
from .zunik import zunik
from .zuoik import zuoik

CONER = 1.0
ZEROI = 0.0
ZEROR = 0.0

def zuni1(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, _NZ, _NLAST, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    NLAST_, oNLAST = _NLAST
    FNUL = _FNUL[0][_FNUL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    PHII_ = [0.0]
    PHIR_ = [0.0]
    SUMI_ = [0.0]
    SUMR_ = [0.0]
    ZETA1I_ = [0.0]
    ZETA1R_ = [0.0]
    ZETA2I_ = [0.0]
    ZETA2R_ = [0.0]
    INIT_ = [0]
    NUF_ = [0]
    NW_ = [0]
    APHI = ASCLE = CRSC = CSCL = C1R = C2I = C2M = C2R = FN = RAST = RS1 = RZI = 0.0
    RZR = STI = STR = S1I = S1R = S2I = S2R = 0.0
    I = IFLAG = K = M = ND = NN = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    BRY = [0.0, 0.0, 0.0]
    CSRR = [0.0, 0.0, 0.0]
    CSSR = [0.0, 0.0, 0.0]
    CWRKI = [0.0]*16
    CWRKR = [0.0]*16
    CYR = [0.0, 0.0]
    CYI = [0.0, 0.0]
    _j = 0
    NZ_[oNZ] = 0
    ND = N
    NLAST_[oNLAST] = 0
    CSCL = 1.0/TOL
    CRSC = TOL
    CSSR[0] = CSCL
    CSSR[1] = CONER
    CSSR[2] = CRSC
    CSRR[0] = CRSC
    CSRR[1] = CONER
    CSRR[2] = CSCL
    BRY[0] = 1000.0*d1mach(([1], 0))/TOL
    FN = max(FNU, 1.0)
    INIT_[0] = 0
    zunik(_ZR, _ZI, ([FN], 0), ([1], 0), ([1], 0), _TOL, (INIT_, 0), (PHIR_, 0), (PHII_, 0), (ZETA1R_, 0), (ZETA1I_, 0), (ZETA2R_, 0), (ZETA2I_, 0), (SUMR_, 0), (SUMI_, 0), (CWRKR, 0), (CWRKI, 0))
    if KODE != 1:
        STR = ZR + ZETA2R_[0]
        STI = ZI + ZETA2I_[0]
        RAST = FN/zabs(([STR], 0), ([STI], 0))
        STR = STR*RAST*RAST
        STI = -(STI*RAST*RAST)
        S1R = -ZETA1R_[0] + STR
        S1I = -ZETA1I_[0] + STI
    else:
        S1R = -ZETA1R_[0] + ZETA2R_[0]
        S1I = -ZETA1I_[0] + ZETA2I_[0]
    RS1 = S1R
    if abs(RS1) > ELIM:
        if RS1 > 0.0:
            NZ_[oNZ] = -1
            return
        NZ_[oNZ] = N
        for I in range(1, N + 1):
            YR_[oYR+I] = ZEROR
            YI_[oYI+I] = ZEROI
        return
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                NN = min(2, ND)
                for I in range(1, NN + 1):
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            FN = FNU + (ND - I)
                            INIT_[0] = 0
                            zunik(_ZR, _ZI, ([FN], 0), ([1], 0), ([0], 0), _TOL, (INIT_, 0), (PHIR_, 0), (PHII_, 0), (ZETA1R_, 0), (ZETA1I_, 0), (ZETA2R_, 0), (ZETA2I_, 0), (SUMR_, 0), (SUMI_, 0), (CWRKR, 0), (CWRKI, 0))
                            if KODE != 1:
                                STR = ZR + ZETA2R_[0]
                                STI = ZI + ZETA2I_[0]
                                RAST = FN/zabs(([STR], 0), ([STI], 0))
                                STR = STR*RAST*RAST
                                STI = -(STI*RAST*RAST)
                                S1R = -ZETA1R_[0] + STR
                                S1I = -ZETA1I_[0] + STI + ZI
                            else:
                                S1R = -ZETA1R_[0] + ZETA2R_[0]
                                S1I = -ZETA1I_[0] + ZETA2I_[0]
                            RS1 = S1R
                            if abs(RS1) > ELIM:
                                _p1 = 110
                                _j = 110
                                break
                            if I == 1:
                                IFLAG = 2
                            if not abs(RS1) < ALIM:
                                APHI = zabs((PHIR_, 0), (PHII_, 0))
                                RS1 = RS1 + log(APHI)
                                if abs(RS1) > ELIM:
                                    _p1 = 110
                                    _j = 110
                                    break
                                if I == 1:
                                    IFLAG = 1
                                if RS1 < 0.0:
                                    _p2 = 60
                                    continue
                                if I == 1:
                                    IFLAG = 3
                            _p2 = 60
                        if _p2 == 60:
                            S2R = PHIR_[0]*SUMR_[0] - PHII_[0]*SUMI_[0]
                            S2I = PHIR_[0]*SUMI_[0] + PHII_[0]*SUMR_[0]
                            STR = exp(S1R)*CSSR[IFLAG-1]
                            S1R = STR*cos(S1I)
                            S1I = STR*sin(S1I)
                            STR = S2R*S1R - S2I*S1I
                            S2I = S2R*S1I + S2I*S1R
                            S2R = STR
                            if IFLAG == 1:
                                zuchk(([S2R], 0), ([S2I], 0), (NW_, 0), (BRY, 0), _TOL)
                                if NW_[0] != 0:
                                    _p1 = 110
                                    _j = 110
                                    break
                            CYR[I-1] = S2R
                            CYI[I-1] = S2I
                            M = ND - I + 1
                            YR_[oYR+M] = S2R*CSRR[IFLAG-1]
                            YI_[oYI+M] = S2I*CSRR[IFLAG-1]
                        break
                    if _j: break
                if _j:
                    _j = 0; continue
                if ND <= 2:
                    return
                RAST = 1.0/zabs(_ZR, _ZI)
                STR = ZR*RAST
                STI = -(ZI*RAST)
                RZR = (STR + STR)*RAST
                RZI = (STI + STI)*RAST
                BRY[1] = 1.0/BRY[0]
                BRY[2] = d1mach(([2], 0))
                S1R = CYR[0]
                S1I = CYI[0]
                S2R = CYR[1]
                S2I = CYI[1]
                C1R = CSRR[IFLAG-1]
                ASCLE = BRY[IFLAG-1]
                K = ND - 2
                FN = float(K)
                for I in range(3, ND + 1):
                    C2R = S2R
                    C2I = S2I
                    S2R = S1R + (FNU + FN)*(RZR*C2R - RZI*C2I)
                    S2I = S1I + (FNU + FN)*(RZR*C2I + RZI*C2R)
                    S1R = C2R
                    S1I = C2I
                    C2R = S2R*C1R
                    C2I = S2I*C1R
                    YR_[oYR+K] = C2R
                    YI_[oYI+K] = C2I
                    K = K - 1
                    FN = FN - 1.0
                    if not IFLAG >= 3:
                        STR = abs(C2R)
                        STI = abs(C2I)
                        C2M = max(STR, STI)
                        if C2M <= ASCLE:
                            continue
                        IFLAG = IFLAG + 1
                        ASCLE = BRY[IFLAG-1]
                        S1R = S1R*C1R
                        S1I = S1I*C1R
                        S2R = C2R
                        S2I = C2I
                        S1R = S1R*CSSR[IFLAG-1]
                        S1I = S1I*CSSR[IFLAG-1]
                        S2R = S2R*CSSR[IFLAG-1]
                        S2I = S2I*CSSR[IFLAG-1]
                        C1R = CSRR[IFLAG-1]
                return
            if _p1 == 110:
                if RS1 > 0.0:
                    NZ_[oNZ] = -1
                    return
                YR_[oYR+ND] = ZEROR
                YI_[oYI+ND] = ZEROI
                NZ_[oNZ] = NZ_[oNZ] + 1
                ND = ND - 1
                if ND == 0:
                    return
                zuoik(_ZR, _ZI, _FNU, _KODE, ([1], 0), ([ND], 0), _YR, _YI, (NUF_, 0), _TOL, _ELIM, _ALIM)
                if NUF_[0] < 0:
                    NZ_[oNZ] = -1
                    return
                ND = ND - NUF_[0]
                NZ_[oNZ] = NZ_[oNZ] + NUF_[0]
                if ND == 0:
                    return
                FN = FNU + (ND - 1)
                if FN >= FNUL:
                    _j = 30
                    break
            break
        if _j:
            _j = 0; continue
        break
    NLAST_[oNLAST] = ND
    return
