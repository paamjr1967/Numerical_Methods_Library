from .cuni1 import cuni1
from .cuni2 import cuni2
from .r1mach import r1mach

def cbuni(_Z, _FNU, _KODE, _N, _Y, _NZ, _NUI, _NLAST, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    NUI = _NUI[0][_NUI[1]]
    NLAST_, oNLAST = _NLAST
    FNUL = _FNUL[0][_FNUL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    NW_ = [0]
    CSCL = CSCR = RZ = ST = S1 = S2 = complex(0.0, 0.0)
    AX = AY = DFNU = FNUI = GNU = XX = YY = ASCLE = STR = STI = STM = 0.0
    IFLAG = IFORM = K = NL = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
    BRY = [0.0, 0.0, 0.0]
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            XX = Z.real
            YY = Z.imag
            AX = abs(XX)*1.7321
            AY = abs(YY)
            IFORM = 1
            if AY > AX:
                IFORM = 2
            if NUI == 0:
                _p1 = 60
                continue
            FNUI = float(NUI)
            DFNU = FNU + (N - 1)
            GNU = DFNU + FNUI
            if IFORM != 2:
                cuni1(_Z, ([GNU], 0), _KODE, ([2], 0), (CY, 0), (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            else:
                cuni2(_Z, ([GNU], 0), _KODE, ([2], 0), (CY, 0), (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            if not NW_[0] < 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if NW_[0] != 0:
                            NLAST_[oNLAST] = N
                            return
                        AY = abs(CY[0])
                        BRY[0] = 1000.0*r1mach(([1], 0))/TOL
                        BRY[1] = 1.0/BRY[0]
                        BRY[2] = BRY[1]
                        IFLAG = 2
                        ASCLE = BRY[1]
                        AX = 1.0
                        CSCL = complex(AX, 0.0)
                        if not AY > BRY[0]:
                            IFLAG = 1
                            ASCLE = BRY[0]
                            AX = 1.0/TOL
                            CSCL = complex(AX, 0.0)
                        else:
                            if AY < BRY[1]:
                                _p2 = 25
                                continue
                            IFLAG = 3
                            ASCLE = BRY[2]
                            AX = TOL
                            CSCL = complex(AX, 0.0)
                        _p2 = 25
                    if _p2 == 25:
                        AY = 1.0/AX
                        CSCR = complex(AY, 0.0)
                        S1 = CY[1]*CSCL
                        S2 = CY[0]*CSCL
                        RZ = complex(2.0, 0.0)/Z
                        for I in range(1, NUI + 1):
                            ST = S2
                            S2 = complex(DFNU + FNUI, 0.0)*RZ*S2 + S1
                            S1 = ST
                            FNUI = FNUI - 1.0
                            if not IFLAG >= 3:
                                ST = S2*CSCR
                                STR = ST.real
                                STI = ST.imag
                                STR = abs(STR)
                                STI = abs(STI)
                                STM = max(STR, STI)
                                if STM <= ASCLE:
                                    continue
                                IFLAG = IFLAG + 1
                                ASCLE = BRY[IFLAG-1]
                                S1 = S1*CSCR
                                S2 = ST
                                AX = AX*TOL
                                AY = 1.0/AX
                                CSCL = complex(AX, 0.0)
                                CSCR = complex(AY, 0.0)
                                S1 = S1*CSCL
                                S2 = S2*CSCL
                        Y_[oY+N] = S2*CSCR
                        if N == 1:
                            return
                        NL = N - 1
                        FNUI = float(NL)
                        K = NL
                        for I in range(1, NL + 1):
                            ST = S2
                            S2 = complex(FNU + FNUI, 0.0)*RZ*S2 + S1
                            S1 = ST
                            ST = S2*CSCR
                            Y_[oY+K] = ST
                            FNUI = FNUI - 1.0
                            K = K - 1
                            if not IFLAG >= 3:
                                STR = ST.real
                                STI = ST.imag
                                STR = abs(STR)
                                STI = abs(STI)
                                STM = max(STR, STI)
                                if STM <= ASCLE:
                                    continue
                                IFLAG = IFLAG + 1
                                ASCLE = BRY[IFLAG-1]
                                S1 = S1*CSCR
                                S2 = ST
                                AX = AX*TOL
                                AY = 1.0/AX
                                CSCL = complex(AX, 0.0)
                                CSCR = complex(AY, 0.0)
                                S1 = S1*CSCL
                                S2 = S2*CSCL
                        return
                    break
            _p1 = 50
        if _p1 == 50:
            NZ_[oNZ] = -1
            if NW_[0] == -2:
                NZ_[oNZ] = -2
            return
        if _p1 == 60:
            if IFORM != 2:
                cuni1(_Z, _FNU, _KODE, _N, _Y, (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            else:
                cuni2(_Z, _FNU, _KODE, _N, _Y, (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            if NW_[0] < 0:
                _p1 = 50
                continue
            NZ_[oNZ] = NW_[0]
            return
        break
