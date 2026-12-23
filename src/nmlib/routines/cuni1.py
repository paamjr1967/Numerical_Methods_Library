from .._rt import cos, exp, log, sin
from .cuchk import cuchk
from .cunik import cunik
from .cuoik import cuoik
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
CZERO = complex(0.0, 0.0)

def cuni1(_Z, _FNU, _KODE, _N, _Y, _NZ, _NLAST, _FNUL, _TOL, _ELIM, _ALIM):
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
    PHI_ = [complex(0.0, 0.0)]
    SUM_ = [complex(0.0, 0.0)]
    ZETA1_ = [complex(0.0, 0.0)]
    ZETA2_ = [complex(0.0, 0.0)]
    INIT_ = [0]
    NUF_ = [0]
    NW_ = [0]
    CFN = CRSC = CSCL = C1 = C2 = RZ = S1 = S2 = complex(0.0, 0.0)
    APHI = ASCLE = C2I = C2M = C2R = FN = RS1 = YY = 0.0
    I = IFLAG = K = M = ND = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CSR = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CSS = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CWRK = [complex(0.0, 0.0)]*16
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
    FN = max(FNU, 1.0)
    INIT_[0] = 0
    cunik(_Z, ([FN], 0), ([1], 0), ([1], 0), _TOL, (INIT_, 0), (PHI_, 0), (ZETA1_, 0), (ZETA2_, 0), (SUM_, 0), (CWRK, 0))
    if KODE != 1:
        CFN = complex(FN, 0.0)
        S1 = -ZETA1_[0] + CFN*(CFN/(Z + ZETA2_[0]))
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
                            INIT_[0] = 0
                            cunik(_Z, ([FN], 0), ([1], 0), ([0], 0), _TOL, (INIT_, 0), (PHI_, 0), (ZETA1_, 0), (ZETA2_, 0), (SUM_, 0), (CWRK, 0))
                            if KODE != 1:
                                CFN = complex(FN, 0.0)
                                YY = Z.imag
                                S1 = -ZETA1_[0] + CFN*(CFN/(Z + ZETA2_[0])) + complex(0.0, YY)
                            else:
                                S1 = -ZETA1_[0] + ZETA2_[0]
                            RS1 = S1.real
                            if abs(RS1) > ELIM:
                                _p1 = 110
                                _j = 110
                                break
                            if I == 1:
                                IFLAG = 2
                            if not abs(RS1) < ALIM:
                                APHI = abs(PHI_[0])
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
                            S2 = PHI_[0]*SUM_[0]
                            C2R = S1.real
                            C2I = S1.imag
                            C2M = exp(C2R)*CSS[IFLAG-1].real
                            S1 = complex(C2M, 0.0)*complex(cos(C2I), sin(C2I))
                            S2 = S2*S1
                            if IFLAG == 1:
                                cuchk(([S2], 0), (NW_, 0), (BRY, 0), _TOL)
                                if NW_[0] != 0:
                                    _p1 = 110
                                    _j = 110
                                    break
                            M = ND - I + 1
                            CY[I-1] = S2
                            Y_[oY+M] = S2*CSR[IFLAG-1]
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
            if _p1 == 110:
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
                if FN >= FNUL:
                    _j = 30
                    break
            break
        if _j:
            _j = 0; continue
        break
    NLAST_[oNLAST] = ND
    return
