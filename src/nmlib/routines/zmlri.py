from .._rt import exp, sqrt
from .d1mach import d1mach
from .dgamln import dgamln
from .zabs import zabs
from .zexp import zexp
from .zlog import zlog
from .zmlt import zmlt

CONEI = 0.0
CONER = 1.0
ZEROI = 0.0
ZEROR = 0.0

def zmlri(_ZR, _ZI, _FNU, _KODE, _N, _YR, _YI, _NZ, _TOL):
    """Subsidiary to ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    CNORMI_ = [0.0]
    CNORMR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    IDUM_ = [0]
    ACK = AK = AP = AT = AZ = BK = CKI = CKR = FKAP = FKK = FLAM = FNF = 0.0
    PTI = PTR = P1I = P1R = P2I = P2R = RAZ = RHO = RHO2 = RZI = RZR = SCLE = 0.0
    SUMI = SUMR = TFNF = TST = 0.0
    I = IAZ = IFNU = INU = ITIME = K = KK = KM = M = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            SCLE = d1mach(([1], 0))/TOL
            NZ_[oNZ] = 0
            AZ = zabs(_ZR, _ZI)
            IAZ = int(AZ)
            IFNU = int(FNU)
            INU = IFNU + N - 1
            AT = IAZ + 1.0
            RAZ = 1.0/AZ
            STR_[0] = ZR*RAZ
            STI_[0] = -(ZI*RAZ)
            CKR = STR_[0]*AT*RAZ
            CKI = STI_[0]*AT*RAZ
            RZR = (STR_[0] + STR_[0])*RAZ
            RZI = (STI_[0] + STI_[0])*RAZ
            P1R = ZEROR
            P1I = ZEROI
            P2R = CONER
            P2I = CONEI
            ACK = (AT + 1.0)*RAZ
            RHO = ACK + sqrt(ACK*ACK - 1.0)
            RHO2 = RHO*RHO
            TST = (RHO2 + RHO2)/((RHO2 - 1.0)*(RHO - 1.0))
            TST = TST/TOL
            AK = AT
            _r2 = range(1, 81)
            for I in _r2:
                PTR = P2R
                PTI = P2I
                P2R = P1R - (CKR*PTR - CKI*PTI)
                P2I = P1I - (CKI*PTR + CKR*PTI)
                P1R = PTR
                P1I = PTI
                CKR = CKR + RZR
                CKI = CKI + RZI
                AP = zabs(([P2R], 0), ([P2I], 0))
                if AP > TST*AK*AK:
                    _p1 = 20
                    _j = 20
                    break
                AK = AK + 1.0
            else: I = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            NZ_[oNZ] = -2
            return
        if _p1 == 20:
            I = I + 1
            K = 0
            if not INU < IAZ:
                P1R = ZEROR
                P1I = ZEROI
                P2R = CONER
                P2I = CONEI
                AT = INU + 1.0
                STR_[0] = ZR*RAZ
                STI_[0] = -(ZI*RAZ)
                CKR = STR_[0]*AT*RAZ
                CKI = STI_[0]*AT*RAZ
                ACK = AT*RAZ
                TST = sqrt(ACK/TOL)
                ITIME = 1
                _r3 = range(1, 81)
                for K in _r3:
                    PTR = P2R
                    PTI = P2I
                    P2R = P1R - (CKR*PTR - CKI*PTI)
                    P2I = P1I - (CKR*PTI + CKI*PTR)
                    P1R = PTR
                    P1I = PTI
                    CKR = CKR + RZR
                    CKI = CKI + RZI
                    AP = zabs(([P2R], 0), ([P2I], 0))
                    if not AP < TST:
                        if ITIME == 2:
                            _p1 = 40
                            _j = 40
                            break
                        ACK = zabs(([CKR], 0), ([CKI], 0))
                        FLAM = ACK + sqrt(ACK*ACK - 1.0)
                        FKAP = AP/zabs(([P1R], 0), ([P1I], 0))
                        RHO = min(FLAM, FKAP)
                        TST = TST*sqrt(RHO/(RHO*RHO - 1.0))
                        ITIME = 2
                else: K = _r3.start + len(_r3)*_r3.step
                if _j:
                    _j = 0; continue
                NZ_[oNZ] = -2
                return
            _p1 = 40
        if _p1 == 40:
            K = K + 1
            KK = max(I + IAZ, K + INU)
            FKK = float(KK)
            P1R = ZEROR
            P1I = ZEROI
            P2R = SCLE
            P2I = ZEROI
            FNF = FNU - IFNU
            TFNF = FNF + FNF
            BK = dgamln(([FKK + TFNF + 1.0], 0), (IDUM_, 0)) - dgamln(([FKK + 1.0], 0), (IDUM_, 0)) - dgamln(([TFNF + 1.0], 0), (IDUM_, 0))
            BK = exp(BK)
            SUMR = ZEROR
            SUMI = ZEROI
            KM = KK - INU
            _r4 = range(1, KM + 1)
            for I in _r4:
                PTR = P2R
                PTI = P2I
                P2R = P1R + (FKK + FNF)*(RZR*PTR - RZI*PTI)
                P2I = P1I + (FKK + FNF)*(RZI*PTR + RZR*PTI)
                P1R = PTR
                P1I = PTI
                AK = 1.0 - TFNF/(FKK + TFNF)
                ACK = BK*AK
                SUMR = SUMR + (ACK + BK)*P1R
                SUMI = SUMI + (ACK + BK)*P1I
                BK = ACK
                FKK = FKK - 1.0
            else: I = _r4.start + len(_r4)*_r4.step
            YR_[oYR+N] = P2R
            YI_[oYI+N] = P2I
            if N != 1:
                _r5 = range(2, N + 1)
                for I in _r5:
                    PTR = P2R
                    PTI = P2I
                    P2R = P1R + (FKK + FNF)*(RZR*PTR - RZI*PTI)
                    P2I = P1I + (FKK + FNF)*(RZI*PTR + RZR*PTI)
                    P1R = PTR
                    P1I = PTI
                    AK = 1.0 - TFNF/(FKK + TFNF)
                    ACK = BK*AK
                    SUMR = SUMR + (ACK + BK)*P1R
                    SUMI = SUMI + (ACK + BK)*P1I
                    BK = ACK
                    FKK = FKK - 1.0
                    M = N - I + 1
                    YR_[oYR+M] = P2R
                    YI_[oYI+M] = P2I
                else: I = _r5.start + len(_r5)*_r5.step
            if not IFNU <= 0:
                _r6 = range(1, IFNU + 1)
                for I in _r6:
                    PTR = P2R
                    PTI = P2I
                    P2R = P1R + (FKK + FNF)*(RZR*PTR - RZI*PTI)
                    P2I = P1I + (FKK + FNF)*(RZR*PTI + RZI*PTR)
                    P1R = PTR
                    P1I = PTI
                    AK = 1.0 - TFNF/(FKK + TFNF)
                    ACK = BK*AK
                    SUMR = SUMR + (ACK + BK)*P1R
                    SUMI = SUMI + (ACK + BK)*P1I
                    BK = ACK
                    FKK = FKK - 1.0
                else: I = _r6.start + len(_r6)*_r6.step
            PTR = ZR
            PTI = ZI
            if KODE == 2:
                PTR = ZEROR
            zlog(([RZR], 0), ([RZI], 0), (STR_, 0), (STI_, 0), (IDUM_, 0))
            P1R = -(FNF*STR_[0]) + PTR
            P1I = -(FNF*STI_[0]) + PTI
            AP = dgamln(([1.0 + FNF], 0), (IDUM_, 0))
            PTR = P1R - AP
            PTI = P1I
            P2R = P2R + SUMR
            P2I = P2I + SUMI
            AP = zabs(([P2R], 0), ([P2I], 0))
            P1R = 1.0/AP
            zexp(([PTR], 0), ([PTI], 0), (STR_, 0), (STI_, 0))
            CKR = STR_[0]*P1R
            CKI = STI_[0]*P1R
            PTR = P2R*P1R
            PTI = -(P2I*P1R)
            zmlt(([CKR], 0), ([CKI], 0), ([PTR], 0), ([PTI], 0), (CNORMR_, 0), (CNORMI_, 0))
            _r7 = range(1, N + 1)
            for I in _r7:
                STR_[0] = YR_[oYR+I]*CNORMR_[0] - YI_[oYI+I]*CNORMI_[0]
                YI_[oYI+I] = YR_[oYR+I]*CNORMI_[0] + YI_[oYI+I]*CNORMR_[0]
                YR_[oYR+I] = STR_[0]
            else: I = _r7.start + len(_r7)*_r7.step
            return
        break
