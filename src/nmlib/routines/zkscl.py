from .._rt import cos, exp, log, sin
from .zabs import zabs
from .zlog import zlog
from .zuchk import zuchk

ZEROI = 0.0
ZEROR = 0.0

def zkscl(_ZRR, _ZRI, _FNU, _N, _YR, _YI, _NZ, _RZR, _RZI, _ASCLE, _TOL, _ELIM):
    """Subsidiary to ZBESK"""
    ZRR = _ZRR[0][_ZRR[1]]
    ZRI = _ZRI[0][_ZRI[1]]
    FNU = _FNU[0][_FNU[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RZR = _RZR[0][_RZR[1]]
    RZI = _RZI[0][_RZI[1]]
    ASCLE = _ASCLE[0][_ASCLE[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    CSI_ = [0.0]
    CSR_ = [0.0]
    IDUM_ = [0]
    NW_ = [0]
    ACS = AS = CKI = CKR = FN = STR = S1I = S1R = S2I = S2R = ZDR = ZDI = 0.0
    CELMR = ELM = HELIM = ALAS = 0.0
    I = IC = KK = NN = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    CYI = [0.0, 0.0]
    CYR = [0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            IC = 0
            NN = min(2, N)
            for I in range(1, NN + 1):
                S1R = YR_[oYR+I]
                S1I = YI_[oYI+I]
                CYR[I-1] = S1R
                CYI[I-1] = S1I
                AS = zabs(([S1R], 0), ([S1I], 0))
                ACS = -ZRR + log(AS)
                NZ_[oNZ] = NZ_[oNZ] + 1
                YR_[oYR+I] = ZEROR
                YI_[oYI+I] = ZEROI
                if not ACS < -ELIM:
                    zlog(([S1R], 0), ([S1I], 0), (CSR_, 0), (CSI_, 0), (IDUM_, 0))
                    CSR_[0] = CSR_[0] - ZRR
                    CSI_[0] = CSI_[0] - ZRI
                    STR = exp(CSR_[0])/TOL
                    CSR_[0] = STR*cos(CSI_[0])
                    CSI_[0] = STR*sin(CSI_[0])
                    zuchk((CSR_, 0), (CSI_, 0), (NW_, 0), _ASCLE, _TOL)
                    if NW_[0] != 0:
                        continue
                    YR_[oYR+I] = CSR_[0]
                    YI_[oYI+I] = CSI_[0]
                    IC = I
                    NZ_[oNZ] = NZ_[oNZ] - 1
            if N == 1:
                return
            if not IC > 1:
                YR_[oYR+1] = ZEROR
                YI_[oYI+1] = ZEROI
                NZ_[oNZ] = 2
            if N == 2:
                return
            if NZ_[oNZ] == 0:
                return
            FN = FNU + 1.0
            CKR = FN*RZR
            CKI = FN*RZI
            S1R = CYR[0]
            S1I = CYI[0]
            S2R = CYR[1]
            S2I = CYI[1]
            HELIM = 0.5*ELIM
            ELM = exp(-ELIM)
            CELMR = ELM
            ZDR = ZRR
            ZDI = ZRI
            for I in range(3, N + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        KK = I
                        CSR_[0] = S2R
                        CSI_[0] = S2I
                        S2R = CKR*CSR_[0] - CKI*CSI_[0] + S1R
                        S2I = CKI*CSR_[0] + CKR*CSI_[0] + S1I
                        S1R = CSR_[0]
                        S1I = CSI_[0]
                        CKR = CKR + RZR
                        CKI = CKI + RZI
                        AS = zabs(([S2R], 0), ([S2I], 0))
                        ALAS = log(AS)
                        ACS = -ZDR + ALAS
                        NZ_[oNZ] = NZ_[oNZ] + 1
                        YR_[oYR+I] = ZEROR
                        YI_[oYI+I] = ZEROI
                        if not ACS < -ELIM:
                            zlog(([S2R], 0), ([S2I], 0), (CSR_, 0), (CSI_, 0), (IDUM_, 0))
                            CSR_[0] = CSR_[0] - ZDR
                            CSI_[0] = CSI_[0] - ZDI
                            STR = exp(CSR_[0])/TOL
                            CSR_[0] = STR*cos(CSI_[0])
                            CSI_[0] = STR*sin(CSI_[0])
                            zuchk((CSR_, 0), (CSI_, 0), (NW_, 0), _ASCLE, _TOL)
                            if NW_[0] != 0:
                                _p2 = 25
                                continue
                            YR_[oYR+I] = CSR_[0]
                            YI_[oYI+I] = CSI_[0]
                            NZ_[oNZ] = NZ_[oNZ] - 1
                            if IC == KK - 1:
                                _p1 = 40
                                _j = 40
                                break
                            IC = KK
                            _j = 30
                            break
                        _p2 = 25
                    if _p2 == 25:
                        if not ALAS < HELIM:
                            ZDR = ZDR - ELIM
                            S1R = S1R*CELMR
                            S1I = S1I*CELMR
                            S2R = S2R*CELMR
                            S2I = S2I*CELMR
                    break
                if _j in (30,):
                    _j = 0; continue
                if _j: break
            if _j:
                _j = 0; continue
            NZ_[oNZ] = N
            if IC == N:
                NZ_[oNZ] = N - 1
            _p1 = 45
            continue
        if _p1 == 40:
            NZ_[oNZ] = KK - 2
            _p1 = 45
        if _p1 == 45:
            for I in range(1, NZ_[oNZ] + 1):
                YR_[oYR+I] = ZEROR
                YI_[oYI+I] = ZEROI
            return
        break
