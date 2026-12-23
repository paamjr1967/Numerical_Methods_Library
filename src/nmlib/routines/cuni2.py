from .._rt import _imod, cos, exp, log, sin
from .cairy import cairy
from .cuchk import cuchk
from .cunhj import cunhj
from .cuoik import cuoik
from .r1mach import r1mach

CI = complex(0.0, 1.0)
CONE = complex(1.0, 0.0)
CZERO = complex(0.0, 0.0)
AIC = 1.2655121234846454
HPI = 1.5707963267948966
CIP = [complex(1.0, 0.0), complex(0.0, 1.0), complex(-1.0, 0.0), complex(0.0, -1.0)]

def cuni2(_Z, _FNU, _KODE, _N, _Y, _NZ, _NLAST, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    NLAST_, oNLAST = _NLAST
    FNUL = _FNUL[0][_FNUL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    AI_ = [complex(0.0, 0.0)]
    ARG_ = [complex(0.0, 0.0)]
    ASUM_ = [complex(0.0, 0.0)]
    BSUM_ = [complex(0.0, 0.0)]
    DAI_ = [complex(0.0, 0.0)]
    PHI_ = [complex(0.0, 0.0)]
    ZETA1_ = [complex(0.0, 0.0)]
    ZETA2_ = [complex(0.0, 0.0)]
    NAI_ = [0]
    NDAI_ = [0]
    NUF_ = [0]
    NW_ = [0]
    IDUM_ = [0]
    CFN = CID = CRSC = CSCL = C1 = C2 = RZ = S1 = S2 = ZB = ZN = ZAR = complex(0.0, 0.0)
    AARG = ANG = APHI = ASCLE = AY = CAR = C2I = C2M = C2R = FN = RS1 = SAR = 0.0
    YY = 0.0
    I = IFLAG = IN = INU = J = K = ND = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CSR = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CSS = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
    BRY = [0.0, 0.0, 0.0]
    _j = 0
    NZ_[oNZ] = 0
    ND = N
    NLAST_[oNLAST] = 0
    CSCL = complex(1.0/TOL, 0.0)
    CRSC = complex(TOL, 0.0)
    CSS[0] = CSCL
    CSS[1] = CONE
    CSS[2] = CRSC
    CSR[0] = CRSC
    CSR[1] = CONE
    CSR[2] = CSCL
    BRY[0] = 1000.0*r1mach(([1], 0))/TOL
    YY = Z.imag
    ZN = -(Z*CI)
    ZB = Z
    CID = -CI
    INU = int(FNU)
    ANG = HPI*(FNU - INU)
    CAR = cos(ANG)
    SAR = sin(ANG)
    C2 = complex(CAR, SAR)
    ZAR = C2
    IN = INU + N - 1
    IN = _imod(IN, 4)
    C2 = C2*CIP[IN]
    if not YY > 0.0:
        ZN = (-ZN).conjugate()
        ZB = ZB.conjugate()
        CID = -CID
        C2 = C2.conjugate()
    FN = max(FNU, 1.0)
    cunhj(([ZN], 0), ([FN], 0), ([1], 0), _TOL, (PHI_, 0), (ARG_, 0), (ZETA1_, 0), (ZETA2_, 0), (ASUM_, 0), (BSUM_, 0))
    if KODE != 1:
        CFN = complex(FNU, 0.0)
        S1 = -ZETA1_[0] + CFN*(CFN/(ZB + ZETA2_[0]))
    else:
        S1 = -ZETA1_[0] + ZETA2_[0]
    RS1 = S1.real
    if abs(RS1) > ELIM:
        if RS1 > 0.0:
            NZ_[oNZ] = -1
            return
        NZ_[oNZ] = N
        for I in range(1, N + 1):
            Y_[oY+I] = CZERO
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
                            cunhj(([ZN], 0), ([FN], 0), ([0], 0), _TOL, (PHI_, 0), (ARG_, 0), (ZETA1_, 0), (ZETA2_, 0), (ASUM_, 0), (BSUM_, 0))
                            if KODE != 1:
                                CFN = complex(FN, 0.0)
                                AY = abs(YY)
                                S1 = -ZETA1_[0] + CFN*(CFN/(ZB + ZETA2_[0])) + complex(0.0, AY)
                            else:
                                S1 = -ZETA1_[0] + ZETA2_[0]
                            RS1 = S1.real
                            if abs(RS1) > ELIM:
                                _p1 = 120
                                _j = 120
                                break
                            if I == 1:
                                IFLAG = 2
                            if not abs(RS1) < ALIM:
                                APHI = abs(PHI_[0])
                                AARG = abs(ARG_[0])
                                RS1 = RS1 + log(APHI) - 0.25*log(AARG) - AIC
                                if abs(RS1) > ELIM:
                                    _p1 = 120
                                    _j = 120
                                    break
                                if I == 1:
                                    IFLAG = 1
                                if RS1 < 0.0:
                                    _p2 = 70
                                    continue
                                if I == 1:
                                    IFLAG = 3
                            _p2 = 70
                        if _p2 == 70:
                            cairy((ARG_, 0), ([0], 0), ([2], 0), (AI_, 0), (NAI_, 0), (IDUM_, 0))
                            cairy((ARG_, 0), ([1], 0), ([2], 0), (DAI_, 0), (NDAI_, 0), (IDUM_, 0))
                            S2 = PHI_[0]*(AI_[0]*ASUM_[0] + DAI_[0]*BSUM_[0])
                            C2R = S1.real
                            C2I = S1.imag
                            C2M = exp(C2R)*CSS[IFLAG-1].real
                            S1 = complex(C2M, 0.0)*complex(cos(C2I), sin(C2I))
                            S2 = S2*S1
                            if IFLAG == 1:
                                cuchk(([S2], 0), (NW_, 0), (BRY, 0), _TOL)
                                if NW_[0] != 0:
                                    _p1 = 120
                                    _j = 120
                                    break
                            if YY <= 0.0:
                                S2 = S2.conjugate()
                            J = ND - I + 1
                            S2 = S2*C2
                            CY[I-1] = S2
                            Y_[oY+J] = S2*CSR[IFLAG-1]
                            C2 = C2*CID
                        break
                    if _j: break
                if _j:
                    _j = 0; continue
                if ND <= 2:
                    return
                RZ = complex(2.0, 0.0)/Z
                BRY[1] = 1.0/BRY[0]
                BRY[2] = r1mach(([2], 0))
                S1 = CY[0]
                S2 = CY[1]
                C1 = CSR[IFLAG-1]
                ASCLE = BRY[IFLAG-1]
                K = ND - 2
                FN = float(K)
                for I in range(3, ND + 1):
                    C2 = S2
                    S2 = S1 + complex(FNU + FN, 0.0)*RZ*S2
                    S1 = C2
                    C2 = S2*C1
                    Y_[oY+K] = C2
                    K = K - 1
                    FN = FN - 1.0
                    if not IFLAG >= 3:
                        C2R = C2.real
                        C2I = C2.imag
                        C2R = abs(C2R)
                        C2I = abs(C2I)
                        C2M = max(C2R, C2I)
                        if C2M <= ASCLE:
                            continue
                        IFLAG = IFLAG + 1
                        ASCLE = BRY[IFLAG-1]
                        S1 = S1*C1
                        S2 = C2
                        S1 = S1*CSS[IFLAG-1]
                        S2 = S2*CSS[IFLAG-1]
                        C1 = CSR[IFLAG-1]
                return
            if _p1 == 120:
                if RS1 > 0.0:
                    NZ_[oNZ] = -1
                    return
                Y_[oY+ND] = CZERO
                NZ_[oNZ] = NZ_[oNZ] + 1
                ND = ND - 1
                if ND == 0:
                    return
                cuoik(_Z, _FNU, _KODE, ([1], 0), ([ND], 0), _Y, (NUF_, 0), _TOL, _ELIM, _ALIM)
                if NUF_[0] < 0:
                    NZ_[oNZ] = -1
                    return
                ND = ND - NUF_[0]
                NZ_[oNZ] = NZ_[oNZ] + NUF_[0]
                if ND == 0:
                    return
                FN = FNU + (ND - 1)
                if FN < FNUL:
                    NLAST_[oNLAST] = ND
                    return
                IN = INU + ND - 1
                IN = _imod(IN, 4) + 1
                C2 = ZAR*CIP[IN-1]
                if YY <= 0.0:
                    C2 = C2.conjugate()
                _j = 40
                break
            break
        if _j:
            _j = 0; continue
        break
