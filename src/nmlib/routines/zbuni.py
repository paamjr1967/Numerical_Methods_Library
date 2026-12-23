from .d1mach import d1mach
from .zabs import zabs
from .zuni1 import zuni1
from .zuni2 import zuni2

def zbuni(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, _NZ, _NUI, _NLAST, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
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
    AX = AY = CSCLR = CSCRR = DFNU = FNUI = GNU = RAZ = RZI = RZR = STI = STR = 0.0
    S1I = S1R = S2I = S2R = ASCLE = C1R = C1I = C1M = 0.0
    IFLAG = IFORM = K = NL = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    CYI = [0.0, 0.0]
    CYR = [0.0, 0.0]
    BRY = [0.0, 0.0, 0.0]
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            AX = abs(ZR)*1.7321
            AY = abs(ZI)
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
                zuni1(_ZR, _ZI, ([GNU], 0), _KODE, ([2], 0), (CYR, 0), (CYI, 0), (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            else:
                zuni2(_ZR, _ZI, ([GNU], 0), _KODE, ([2], 0), (CYR, 0), (CYI, 0), (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            if not NW_[0] < 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if NW_[0] != 0:
                            NLAST_[oNLAST] = N
                            return
                        STR = zabs((CYR, 0), (CYI, 0))
                        BRY[0] = 1000.0*d1mach(([1], 0))/TOL
                        BRY[1] = 1.0/BRY[0]
                        BRY[2] = BRY[1]
                        IFLAG = 2
                        ASCLE = BRY[1]
                        CSCLR = 1.0
                        if not STR > BRY[0]:
                            IFLAG = 1
                            ASCLE = BRY[0]
                            CSCLR = 1.0/TOL
                        else:
                            if STR < BRY[1]:
                                _p2 = 25
                                continue
                            IFLAG = 3
                            ASCLE = BRY[2]
                            CSCLR = TOL
                        _p2 = 25
                    if _p2 == 25:
                        CSCRR = 1.0/CSCLR
                        S1R = CYR[1]*CSCLR
                        S1I = CYI[1]*CSCLR
                        S2R = CYR[0]*CSCLR
                        S2I = CYI[0]*CSCLR
                        RAZ = 1.0/zabs(_ZR, _ZI)
                        STR = ZR*RAZ
                        STI = -(ZI*RAZ)
                        RZR = (STR + STR)*RAZ
                        RZI = (STI + STI)*RAZ
                        for I in range(1, NUI + 1):
                            STR = S2R
                            STI = S2I
                            S2R = (DFNU + FNUI)*(RZR*STR - RZI*STI) + S1R
                            S2I = (DFNU + FNUI)*(RZR*STI + RZI*STR) + S1I
                            S1R = STR
                            S1I = STI
                            FNUI = FNUI - 1.0
                            if not IFLAG >= 3:
                                STR = S2R*CSCRR
                                STI = S2I*CSCRR
                                C1R = abs(STR)
                                C1I = abs(STI)
                                C1M = max(C1R, C1I)
                                if C1M <= ASCLE:
                                    continue
                                IFLAG = IFLAG + 1
                                ASCLE = BRY[IFLAG-1]
                                S1R = S1R*CSCRR
                                S1I = S1I*CSCRR
                                S2R = STR
                                S2I = STI
                                CSCLR = CSCLR*TOL
                                CSCRR = 1.0/CSCLR
                                S1R = S1R*CSCLR
                                S1I = S1I*CSCLR
                                S2R = S2R*CSCLR
                                S2I = S2I*CSCLR
                        YR_[oYR+N] = S2R*CSCRR
                        YI_[oYI+N] = S2I*CSCRR
                        if N == 1:
                            return
                        NL = N - 1
                        FNUI = float(NL)
                        K = NL
                        for I in range(1, NL + 1):
                            STR = S2R
                            STI = S2I
                            S2R = (FNU + FNUI)*(RZR*STR - RZI*STI) + S1R
                            S2I = (FNU + FNUI)*(RZR*STI + RZI*STR) + S1I
                            S1R = STR
                            S1I = STI
                            STR = S2R*CSCRR
                            STI = S2I*CSCRR
                            YR_[oYR+K] = STR
                            YI_[oYI+K] = STI
                            FNUI = FNUI - 1.0
                            K = K - 1
                            if not IFLAG >= 3:
                                C1R = abs(STR)
                                C1I = abs(STI)
                                C1M = max(C1R, C1I)
                                if C1M <= ASCLE:
                                    continue
                                IFLAG = IFLAG + 1
                                ASCLE = BRY[IFLAG-1]
                                S1R = S1R*CSCRR
                                S1I = S1I*CSCRR
                                S2R = STR
                                S2I = STI
                                CSCLR = CSCLR*TOL
                                CSCRR = 1.0/CSCLR
                                S1R = S1R*CSCLR
                                S1I = S1I*CSCLR
                                S2R = S2R*CSCLR
                                S2I = S2I*CSCLR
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
                zuni1(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            else:
                zuni2(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, (NW_, 0), _NLAST, _FNUL, _TOL, _ELIM, _ALIM)
            if NW_[0] < 0:
                _p1 = 50
                continue
            NZ_[oNZ] = NW_[0]
            return
        break
