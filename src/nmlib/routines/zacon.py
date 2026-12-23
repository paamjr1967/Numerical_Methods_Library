from .._rt import _imod, _sign, cos, sin
from .d1mach import d1mach
from .zabs import zabs
from .zbinu import zbinu
from .zbknu import zbknu
from .zmlt import zmlt
from .zs1s2 import zs1s2

CONER = 1.0
PI = 3.141592653589793
ZEROR = 0.0

def zacon(_ZR, _ZI, _FNU, _KODE, _MR, _N, _YR, _YI, _NZ, _RL, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESH and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RL = _RL[0][_RL[1]]
    FNUL = _FNUL[0][_FNUL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    CSGNI_ = [0.0]
    CSGNR_ = [0.0]
    C1I_ = [0.0]
    C1R_ = [0.0]
    C2I_ = [0.0]
    C2R_ = [0.0]
    PTI_ = [0.0]
    PTR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    IUF_ = [0]
    NW_ = [0]
    ARG = ASCLE = AS2 = AZN = BSCLE = CKI = CKR = CPN = CSCL = CSCR = CSPNI = CSPNR = 0.0
    CSR = C1M = FMR = FN = RAZN = RZI = RZR = SC1I = SC1R = SC2I = SC2R = SGN = 0.0
    SPN = S1I = S1R = S2I = S2R = YY = ZNI = ZNR = 0.0
    I = INU = KFLAG = NN = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    BRY = [0.0, 0.0, 0.0]
    CSRR = [0.0, 0.0, 0.0]
    CSSR = [0.0, 0.0, 0.0]
    CYI = [0.0, 0.0]
    CYR = [0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            ZNR = -ZR
            ZNI = -ZI
            NN = N
            zbinu(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([NN], 0), _YR, _YI, (NW_, 0), _RL, _FNUL, _TOL, _ELIM, _ALIM)
            if not NW_[0] < 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        NN = min(2, N)
                        zbknu(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([NN], 0), (CYR, 0), (CYI, 0), (NW_, 0), _TOL, _ELIM, _ALIM)
                        if NW_[0] != 0:
                            _p1 = 90
                            _j = 90
                            break
                        S1R = CYR[0]
                        S1I = CYI[0]
                        FMR = float(MR)
                        SGN = -_sign(PI, FMR)
                        CSGNR_[0] = ZEROR
                        CSGNI_[0] = SGN
                        if KODE != 1:
                            YY = -ZNI
                            CPN = cos(YY)
                            SPN = sin(YY)
                            zmlt((CSGNR_, 0), (CSGNI_, 0), ([CPN], 0), ([SPN], 0), (CSGNR_, 0), (CSGNI_, 0))
                        INU = int(FNU)
                        ARG = (FNU - INU)*SGN
                        CPN = cos(ARG)
                        SPN = sin(ARG)
                        CSPNR = CPN
                        CSPNI = SPN
                        if _imod(INU, 2) != 0:
                            CSPNR = -CSPNR
                            CSPNI = -CSPNI
                        IUF_[0] = 0
                        C1R_[0] = S1R
                        C1I_[0] = S1I
                        C2R_[0] = YR_[oYR+1]
                        C2I_[0] = YI_[oYI+1]
                        ASCLE = 1000.0*d1mach(([1], 0))/TOL
                        if KODE != 1:
                            zs1s2(([ZNR], 0), ([ZNI], 0), (C1R_, 0), (C1I_, 0), (C2R_, 0), (C2I_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                            NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                            SC1R = C1R_[0]
                            SC1I = C1I_[0]
                        zmlt(([CSPNR], 0), ([CSPNI], 0), (C1R_, 0), (C1I_, 0), (STR_, 0), (STI_, 0))
                        zmlt((CSGNR_, 0), (CSGNI_, 0), (C2R_, 0), (C2I_, 0), (PTR_, 0), (PTI_, 0))
                        YR_[oYR+1] = STR_[0] + PTR_[0]
                        YI_[oYI+1] = STI_[0] + PTI_[0]
                        if N == 1:
                            return
                        CSPNR = -CSPNR
                        CSPNI = -CSPNI
                        S2R = CYR[1]
                        S2I = CYI[1]
                        C1R_[0] = S2R
                        C1I_[0] = S2I
                        C2R_[0] = YR_[oYR+2]
                        C2I_[0] = YI_[oYI+2]
                        if KODE != 1:
                            zs1s2(([ZNR], 0), ([ZNI], 0), (C1R_, 0), (C1I_, 0), (C2R_, 0), (C2I_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                            NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                            SC2R = C1R_[0]
                            SC2I = C1I_[0]
                        zmlt(([CSPNR], 0), ([CSPNI], 0), (C1R_, 0), (C1I_, 0), (STR_, 0), (STI_, 0))
                        zmlt((CSGNR_, 0), (CSGNI_, 0), (C2R_, 0), (C2I_, 0), (PTR_, 0), (PTI_, 0))
                        YR_[oYR+2] = STR_[0] + PTR_[0]
                        YI_[oYI+2] = STI_[0] + PTI_[0]
                        if N == 2:
                            return
                        CSPNR = -CSPNR
                        CSPNI = -CSPNI
                        AZN = zabs(([ZNR], 0), ([ZNI], 0))
                        RAZN = 1.0/AZN
                        STR_[0] = ZNR*RAZN
                        STI_[0] = -(ZNI*RAZN)
                        RZR = (STR_[0] + STR_[0])*RAZN
                        RZI = (STI_[0] + STI_[0])*RAZN
                        FN = FNU + 1.0
                        CKR = FN*RZR
                        CKI = FN*RZI
                        CSCL = 1.0/TOL
                        CSCR = TOL
                        CSSR[0] = CSCL
                        CSSR[1] = CONER
                        CSSR[2] = CSCR
                        CSRR[0] = CSCR
                        CSRR[1] = CONER
                        CSRR[2] = CSCL
                        BRY[0] = ASCLE
                        BRY[1] = 1.0/ASCLE
                        BRY[2] = d1mach(([2], 0))
                        AS2 = zabs(([S2R], 0), ([S2I], 0))
                        KFLAG = 2
                        if not AS2 > BRY[0]:
                            KFLAG = 1
                        else:
                            if AS2 < BRY[1]:
                                _p2 = 60
                                continue
                            KFLAG = 3
                        _p2 = 60
                    if _p2 == 60:
                        BSCLE = BRY[KFLAG-1]
                        S1R = S1R*CSSR[KFLAG-1]
                        S1I = S1I*CSSR[KFLAG-1]
                        S2R = S2R*CSSR[KFLAG-1]
                        S2I = S2I*CSSR[KFLAG-1]
                        CSR = CSRR[KFLAG-1]
                        for I in range(3, N + 1):
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    STR_[0] = S2R
                                    STI_[0] = S2I
                                    S2R = CKR*STR_[0] - CKI*STI_[0] + S1R
                                    S2I = CKR*STI_[0] + CKI*STR_[0] + S1I
                                    S1R = STR_[0]
                                    S1I = STI_[0]
                                    C1R_[0] = S2R*CSR
                                    C1I_[0] = S2I*CSR
                                    STR_[0] = C1R_[0]
                                    STI_[0] = C1I_[0]
                                    C2R_[0] = YR_[oYR+I]
                                    C2I_[0] = YI_[oYI+I]
                                    if KODE != 1:
                                        if IUF_[0] < 0:
                                            _p3 = 70
                                            continue
                                        zs1s2(([ZNR], 0), ([ZNI], 0), (C1R_, 0), (C1I_, 0), (C2R_, 0), (C2I_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                                        NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                                        SC1R = SC2R
                                        SC1I = SC2I
                                        SC2R = C1R_[0]
                                        SC2I = C1I_[0]
                                        if IUF_[0] != 3:
                                            _p3 = 70
                                            continue
                                        IUF_[0] = -4
                                        S1R = SC1R*CSSR[KFLAG-1]
                                        S1I = SC1I*CSSR[KFLAG-1]
                                        S2R = SC2R*CSSR[KFLAG-1]
                                        S2I = SC2I*CSSR[KFLAG-1]
                                        STR_[0] = SC2R
                                        STI_[0] = SC2I
                                    _p3 = 70
                                if _p3 == 70:
                                    PTR_[0] = CSPNR*C1R_[0] - CSPNI*C1I_[0]
                                    PTI_[0] = CSPNR*C1I_[0] + CSPNI*C1R_[0]
                                    YR_[oYR+I] = PTR_[0] + CSGNR_[0]*C2R_[0] - CSGNI_[0]*C2I_[0]
                                    YI_[oYI+I] = PTI_[0] + CSGNR_[0]*C2I_[0] + CSGNI_[0]*C2R_[0]
                                    CKR = CKR + RZR
                                    CKI = CKI + RZI
                                    CSPNR = -CSPNR
                                    CSPNI = -CSPNI
                                    if not KFLAG >= 3:
                                        PTR_[0] = abs(C1R_[0])
                                        PTI_[0] = abs(C1I_[0])
                                        C1M = max(PTR_[0], PTI_[0])
                                        if C1M <= BSCLE:
                                            _j = 80
                                            break
                                        KFLAG = KFLAG + 1
                                        BSCLE = BRY[KFLAG-1]
                                        S1R = S1R*CSR
                                        S1I = S1I*CSR
                                        S2R = STR_[0]
                                        S2I = STI_[0]
                                        S1R = S1R*CSSR[KFLAG-1]
                                        S1I = S1I*CSSR[KFLAG-1]
                                        S2R = S2R*CSSR[KFLAG-1]
                                        S2I = S2I*CSSR[KFLAG-1]
                                        CSR = CSRR[KFLAG-1]
                                break
                            if _j:
                                _j = 0; continue
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 90
        if _p1 == 90:
            NZ_[oNZ] = -1
            if NW_[0] == -2:
                NZ_[oNZ] = -2
            return
        break
