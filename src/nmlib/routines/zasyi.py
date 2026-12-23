from .._rt import _imod, cos, sin, sqrt
from .d1mach import d1mach
from .zabs import zabs
from .zdiv import zdiv
from .zexp import zexp
from .zmlt import zmlt
from .zsqrt import zsqrt

CONEI = 0.0
CONER = 1.0
PI = 3.141592653589793
RTPI = 0.15915494309189535
ZEROI = 0.0
ZEROR = 0.0

def zasyi(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, _NZ, _RL, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RL = _RL[0][_RL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    AK1I_ = [0.0]
    AK1R_ = [0.0]
    CKI_ = [0.0]
    CKR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    AA = AEZ = AK = ARG = ARM = ATOL = AZ = BB = BK = CS1I = CS1R = CS2I = 0.0
    CS2R = CZI = CZR = DFNU = DKI = DKR = DNU2 = EZI = EZR = FDN = P1I = P1R = 0.0
    RAZ = RTR1 = RZI = RZR = S = SGN = SQK = S2I = S2R = TZI = TZR = 0.0
    I = IB = IL = INU = JL = K = KODED = M = NN = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            AZ = zabs(_ZR, _ZI)
            ARM = 1000.0*d1mach(([1], 0))
            RTR1 = sqrt(ARM)
            IL = min(2, N)
            DFNU = FNU + (N - IL)
            RAZ = 1.0/AZ
            STR_[0] = ZR*RAZ
            STI_[0] = -(ZI*RAZ)
            AK1R_[0] = RTPI*STR_[0]*RAZ
            AK1I_[0] = RTPI*STI_[0]*RAZ
            zsqrt((AK1R_, 0), (AK1I_, 0), (AK1R_, 0), (AK1I_, 0))
            CZR = ZR
            CZI = ZI
            if KODE == 2:
                CZR = ZEROR
                CZI = ZI
            if abs(CZR) > ELIM:
                NZ_[oNZ] = -1
                return
            DNU2 = DFNU + DFNU
            KODED = 1
            if not (abs(CZR) > ALIM and N > 2):
                KODED = 0
                zexp(([CZR], 0), ([CZI], 0), (STR_, 0), (STI_, 0))
                zmlt((AK1R_, 0), (AK1I_, 0), (STR_, 0), (STI_, 0), (AK1R_, 0), (AK1I_, 0))
            FDN = 0.0
            if DNU2 > RTR1:
                FDN = DNU2*DNU2
            EZR = ZR*8.0
            EZI = ZI*8.0
            AEZ = 8.0*AZ
            S = TOL/AEZ
            JL = int(RL + RL + 2)
            P1R = ZEROR
            P1I = ZEROI
            if ZI != 0.0:
                INU = int(FNU)
                ARG = (FNU - INU)*PI
                INU = INU + N - IL
                AK = -sin(ARG)
                BK = cos(ARG)
                if ZI < 0.0:
                    BK = -BK
                P1R = AK
                P1I = BK
                if _imod(INU, 2) == 0:
                    _p1 = 30
                    continue
                P1R = -P1R
                P1I = -P1I
            _p1 = 30
        if _p1 == 30:
            _r2 = range(1, IL + 1)
            for K in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        SQK = FDN - 1.0
                        ATOL = S*abs(SQK)
                        SGN = 1.0
                        CS1R = CONER
                        CS1I = CONEI
                        CS2R = CONER
                        CS2I = CONEI
                        CKR_[0] = CONER
                        CKI_[0] = CONEI
                        AK = 0.0
                        AA = 1.0
                        BB = AEZ
                        DKR = EZR
                        DKI = EZI
                        for J in range(1, JL + 1):
                            zdiv((CKR_, 0), (CKI_, 0), ([DKR], 0), ([DKI], 0), (STR_, 0), (STI_, 0))
                            CKR_[0] = STR_[0]*SQK
                            CKI_[0] = STI_[0]*SQK
                            CS2R = CS2R + CKR_[0]
                            CS2I = CS2I + CKI_[0]
                            SGN = -SGN
                            CS1R = CS1R + CKR_[0]*SGN
                            CS1I = CS1I + CKI_[0]*SGN
                            DKR = DKR + EZR
                            DKI = DKI + EZI
                            AA = AA*abs(SQK)/BB
                            BB = BB + AEZ
                            AK = AK + 8.0
                            SQK = SQK - AK
                            if AA <= ATOL:
                                _p3 = 50
                                _j = 50
                                break
                        if _j:
                            _j = 0; continue
                        NZ_[oNZ] = -2
                        return
                    if _p3 == 50:
                        S2R = CS1R
                        S2I = CS1I
                        if not ZR + ZR >= ELIM:
                            TZR = ZR + ZR
                            TZI = ZI + ZI
                            zexp(([-TZR], 0), ([-TZI], 0), (STR_, 0), (STI_, 0))
                            zmlt((STR_, 0), (STI_, 0), ([P1R], 0), ([P1I], 0), (STR_, 0), (STI_, 0))
                            zmlt((STR_, 0), (STI_, 0), ([CS2R], 0), ([CS2I], 0), (STR_, 0), (STI_, 0))
                            S2R = S2R + STR_[0]
                            S2I = S2I + STI_[0]
                        FDN = FDN + 8.0*DFNU + 4.0
                        P1R = -P1R
                        P1I = -P1I
                        M = N - IL + K
                        YR_[oYR+M] = S2R*AK1R_[0] - S2I*AK1I_[0]
                        YI_[oYI+M] = S2R*AK1I_[0] + S2I*AK1R_[0]
                    break
            else: K = _r2.start + len(_r2)*_r2.step
            if N <= 2:
                return
            NN = N
            K = NN - 2
            AK = float(K)
            STR_[0] = ZR*RAZ
            STI_[0] = -(ZI*RAZ)
            RZR = (STR_[0] + STR_[0])*RAZ
            RZI = (STI_[0] + STI_[0])*RAZ
            IB = 3
            for I in range(IB, NN + 1):
                YR_[oYR+K] = (AK + FNU)*(RZR*YR_[oYR+K+1] - RZI*YI_[oYI+K+1]) + YR_[oYR+K+2]
                YI_[oYI+K] = (AK + FNU)*(RZR*YI_[oYI+K+1] + RZI*YR_[oYR+K+1]) + YI_[oYI+K+2]
                AK = AK - 1.0
                K = K - 1
            if KODED == 0:
                return
            zexp(([CZR], 0), ([CZI], 0), (CKR_, 0), (CKI_, 0))
            for I in range(1, NN + 1):
                STR_[0] = YR_[oYR+I]*CKR_[0] - YI_[oYI+I]*CKI_[0]
                YI_[oYI+I] = YR_[oYR+I]*CKI_[0] + YI_[oYI+I]*CKR_[0]
                YR_[oYR+I] = STR_[0]
            return
        break
