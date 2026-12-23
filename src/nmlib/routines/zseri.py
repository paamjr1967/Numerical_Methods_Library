from .._rt import cos, exp, sin, sqrt
from .d1mach import d1mach
from .dgamln import dgamln
from .zabs import zabs
from .zdiv import zdiv
from .zlog import zlog
from .zmlt import zmlt
from .zuchk import zuchk

CONEI = 0.0
CONER = 1.0
ZEROI = 0.0
ZEROR = 0.0

def zseri(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    CKI_ = [0.0]
    CKR_ = [0.0]
    CZI_ = [0.0]
    CZR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    IDUM_ = [0]
    NW_ = [0]
    AA = ACZ = AK = AK1I = AK1R = ARM = ASCLE = ATOL = AZ = COEFI = COEFR = CRSCR = 0.0
    DFNU = FNUP = HZI = HZR = RAZ = RS = RTR1 = RZI = RZR = S = SS = S1I = 0.0
    S1R = S2I = S2R = 0.0
    I = IB = IFLAG = IL = K = L = M = NN = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    WI = [0.0, 0.0]
    WR = [0.0, 0.0]
    _j = 0
    NZ_[oNZ] = 0
    AZ = zabs(_ZR, _ZI)
    if AZ != 0.0:
        ARM = 1000.0*d1mach(([1], 0))
        RTR1 = sqrt(ARM)
        CRSCR = 1.0
        IFLAG = 0
        if not AZ < ARM:
            _p1 = 0
            while True:
                if _p1 == 0:
                    HZR = 0.5*ZR
                    HZI = 0.5*ZI
                    CZR_[0] = ZEROR
                    CZI_[0] = ZEROI
                    if not AZ <= RTR1:
                        zmlt(([HZR], 0), ([HZI], 0), ([HZR], 0), ([HZI], 0), (CZR_, 0), (CZI_, 0))
                    ACZ = zabs((CZR_, 0), (CZI_, 0))
                    NN = N
                    zlog(([HZR], 0), ([HZI], 0), (CKR_, 0), (CKI_, 0), (IDUM_, 0))
                    _p1 = 20
                if _p1 == 20:
                    DFNU = FNU + (NN - 1)
                    FNUP = DFNU + 1.0
                    AK1R = CKR_[0]*DFNU
                    AK1I = CKI_[0]*DFNU
                    AK = dgamln(([FNUP], 0), (IDUM_, 0))
                    AK1R = AK1R - AK
                    if KODE == 2:
                        AK1R = AK1R - ZR
                    if AK1R > -ELIM:
                        _p1 = 40
                        continue
                    _p1 = 30
                if _p1 == 30:
                    NZ_[oNZ] = NZ_[oNZ] + 1
                    YR_[oYR+NN] = ZEROR
                    YI_[oYI+NN] = ZEROI
                    if ACZ > DFNU:
                        NZ_[oNZ] = -NZ_[oNZ]
                        return
                    NN = NN - 1
                    if NN == 0:
                        return
                    _p1 = 20
                    continue
                if _p1 == 40:
                    if not AK1R > -ALIM:
                        IFLAG = 1
                        SS = 1.0/TOL
                        CRSCR = TOL
                        ASCLE = ARM*SS
                    AA = exp(AK1R)
                    if IFLAG == 1:
                        AA = AA*SS
                    COEFR = AA*cos(AK1I)
                    COEFI = AA*sin(AK1I)
                    ATOL = TOL*ACZ/FNUP
                    IL = min(2, NN)
                    for I in range(1, IL + 1):
                        DFNU = FNU + (NN - I)
                        FNUP = DFNU + 1.0
                        S1R = CONER
                        S1I = CONEI
                        if not ACZ < TOL*FNUP:
                            AK1R = CONER
                            AK1I = CONEI
                            AK = FNUP + 2.0
                            S = FNUP
                            AA = 2.0
                            while True:
                                RS = 1.0/S
                                STR_[0] = AK1R*CZR_[0] - AK1I*CZI_[0]
                                STI_[0] = AK1R*CZI_[0] + AK1I*CZR_[0]
                                AK1R = STR_[0]*RS
                                AK1I = STI_[0]*RS
                                S1R = S1R + AK1R
                                S1I = S1I + AK1I
                                S = S + AK
                                AK = AK + 2.0
                                AA = AA*ACZ*RS
                                if AA > ATOL:
                                    continue
                                break
                        S2R = S1R*COEFR - S1I*COEFI
                        S2I = S1R*COEFI + S1I*COEFR
                        WR[I-1] = S2R
                        WI[I-1] = S2I
                        if IFLAG != 0:
                            zuchk(([S2R], 0), ([S2I], 0), (NW_, 0), ([ASCLE], 0), _TOL)
                            if NW_[0] != 0:
                                _p1 = 30
                                _j = 30
                                break
                        M = NN - I + 1
                        YR_[oYR+M] = S2R*CRSCR
                        YI_[oYI+M] = S2I*CRSCR
                        if I != IL:
                            zdiv(([COEFR], 0), ([COEFI], 0), ([HZR], 0), ([HZI], 0), (STR_, 0), (STI_, 0))
                            COEFR = STR_[0]*DFNU
                            COEFI = STI_[0]*DFNU
                    if _j:
                        _j = 0; continue
                    if NN <= 2:
                        return
                    K = NN - 2
                    AK = float(K)
                    RAZ = 1.0/AZ
                    STR_[0] = ZR*RAZ
                    STI_[0] = -(ZI*RAZ)
                    RZR = (STR_[0] + STR_[0])*RAZ
                    RZI = (STI_[0] + STI_[0])*RAZ
                    if IFLAG == 1:
                        _p1 = 120
                        continue
                    IB = 3
                    _p1 = 100
                if _p1 == 100:
                    for I in range(IB, NN + 1):
                        YR_[oYR+K] = (AK + FNU)*(RZR*YR_[oYR+K+1] - RZI*YI_[oYI+K+1]) + YR_[oYR+K+2]
                        YI_[oYI+K] = (AK + FNU)*(RZR*YI_[oYI+K+1] + RZI*YR_[oYR+K+1]) + YI_[oYI+K+2]
                        AK = AK - 1.0
                        K = K - 1
                    return
                if _p1 == 120:
                    S1R = WR[0]
                    S1I = WI[0]
                    S2R = WR[1]
                    S2I = WI[1]
                    _r2 = range(3, NN + 1)
                    for L in _r2:
                        CKR_[0] = S2R
                        CKI_[0] = S2I
                        S2R = S1R + (AK + FNU)*(RZR*CKR_[0] - RZI*CKI_[0])
                        S2I = S1I + (AK + FNU)*(RZR*CKI_[0] + RZI*CKR_[0])
                        S1R = CKR_[0]
                        S1I = CKI_[0]
                        CKR_[0] = S2R*CRSCR
                        CKI_[0] = S2I*CRSCR
                        YR_[oYR+K] = CKR_[0]
                        YI_[oYI+K] = CKI_[0]
                        AK = AK - 1.0
                        K = K - 1
                        if zabs((CKR_, 0), (CKI_, 0)) > ASCLE:
                            _p1 = 140
                            _j = 140
                            break
                    else: L = _r2.start + len(_r2)*_r2.step
                    if _j:
                        _j = 0; continue
                    return
                if _p1 == 140:
                    IB = L + 1
                    if IB > NN:
                        return
                    _p1 = 100
                    continue
                break
        NZ_[oNZ] = N
        if FNU == 0.0:
            NZ_[oNZ] = NZ_[oNZ] - 1
    YR_[oYR+1] = ZEROR
    YI_[oYI+1] = ZEROI
    if FNU == 0.0:
        YR_[oYR+1] = CONER
        YI_[oYI+1] = CONEI
    if N == 1:
        return
    for I in range(2, N + 1):
        YR_[oYR+I] = ZEROR
        YI_[oYI+I] = ZEROI
    return
