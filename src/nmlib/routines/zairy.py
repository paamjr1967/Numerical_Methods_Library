from .._rt import _pow, log, sqrt
from .d1mach import d1mach
from .i1mach import i1mach
from .zabs import zabs
from .zacai import zacai
from .zbknu import zbknu
from .zexp import zexp
from .zsqrt import zsqrt

COEF = 0.18377629847393068
CONEI = 0.0
CONER = 1.0
C1 = 0.3550280538878172
C2 = 0.2588194037928068
TTH = 0.6666666666666666
ZEROI = 0.0
ZEROR = 0.0

def zairy(_ZR, _ZI, _ID, _KODE, _AIR, _AII, _NZ, _IERR):
    """Compute the Airy function Ai(z) or its derivative dAi/dz for complex argument z.  A scaling option is available to help avoid underflow and overflow."""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    ID = _ID[0][_ID[1]]
    KODE = _KODE[0][_KODE[1]]
    AIR_, oAIR = _AIR
    AII_, oAII = _AII
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    CSQI_ = [0.0]
    CSQR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    NN_ = [0]
    AA = AD = AK = ALIM = ATRM = AZ = AZ3 = BK = CC = CK = DIG = DK = 0.0
    D1 = D2 = ELIM = FID = FNU = PTR = RL = R1M5 = SFAC = S1I = S1R = S2I = 0.0
    S2R = TOL = TRM1I = TRM1R = TRM2I = TRM2R = ZTAI = ZTAR = Z3I = Z3R = ALAZ = BB = 0.0
    IFLAG = K = K1 = K2 = MR = 0
    CYI = [0.0]
    CYR = [0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            if ID < 0 or ID > 1:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            AZ = zabs(_ZR, _ZI)
            TOL = max(d1mach(([4], 0)), 1e-18)
            FID = float(ID)
            if not AZ > 1.0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        S1R = CONER
                        S1I = CONEI
                        S2R = CONER
                        S2I = CONEI
                        if AZ < TOL:
                            _p1 = 170
                            _j = 170
                            break
                        AA = AZ*AZ
                        if not AA < TOL/AZ:
                            TRM1R = CONER
                            TRM1I = CONEI
                            TRM2R = CONER
                            TRM2I = CONEI
                            ATRM = 1.0
                            STR_[0] = ZR*ZR - ZI*ZI
                            STI_[0] = ZR*ZI + ZI*ZR
                            Z3R = STR_[0]*ZR - STI_[0]*ZI
                            Z3I = STR_[0]*ZI + STI_[0]*ZR
                            AZ3 = AZ*AA
                            AK = 2.0 + FID
                            BK = 3.0 - FID - FID
                            CK = 4.0 - FID
                            DK = 3.0 + FID + FID
                            D1 = AK*DK
                            D2 = BK*CK
                            AD = min(D1, D2)
                            AK = 24.0 + 9.0*FID
                            BK = 30.0 - 9.0*FID
                            _r3 = range(1, 26)
                            for K in _r3:
                                STR_[0] = (TRM1R*Z3R - TRM1I*Z3I)/D1
                                TRM1I = (TRM1R*Z3I + TRM1I*Z3R)/D1
                                TRM1R = STR_[0]
                                S1R = S1R + TRM1R
                                S1I = S1I + TRM1I
                                STR_[0] = (TRM2R*Z3R - TRM2I*Z3I)/D2
                                TRM2I = (TRM2R*Z3I + TRM2I*Z3R)/D2
                                TRM2R = STR_[0]
                                S2R = S2R + TRM2R
                                S2I = S2I + TRM2I
                                ATRM = ATRM*AZ3/AD
                                D1 = D1 + AK
                                D2 = D2 + BK
                                AD = min(D1, D2)
                                if ATRM < TOL*AD:
                                    _p2 = 40
                                    _j = 40
                                    break
                                AK = AK + 18.0
                                BK = BK + 18.0
                            else: K = _r3.start + len(_r3)*_r3.step
                            if _j:
                                _j = 0; continue
                        _p2 = 40
                    if _p2 == 40:
                        if ID != 1:
                            AIR_[oAIR] = S1R*C1 - C2*(ZR*S2R - ZI*S2I)
                            AII_[oAII] = S1I*C1 - C2*(ZR*S2I + ZI*S2R)
                            if KODE == 1:
                                return
                            zsqrt(_ZR, _ZI, (STR_, 0), (STI_, 0))
                            ZTAR = TTH*(ZR*STR_[0] - ZI*STI_[0])
                            ZTAI = TTH*(ZR*STI_[0] + ZI*STR_[0])
                            zexp(([ZTAR], 0), ([ZTAI], 0), (STR_, 0), (STI_, 0))
                            PTR = AIR_[oAIR]*STR_[0] - AII_[oAII]*STI_[0]
                            AII_[oAII] = AIR_[oAIR]*STI_[0] + AII_[oAII]*STR_[0]
                            AIR_[oAIR] = PTR
                            return
                        AIR_[oAIR] = -(S2R*C2)
                        AII_[oAII] = -(S2I*C2)
                        if not AZ <= TOL:
                            STR_[0] = ZR*S1R - ZI*S1I
                            STI_[0] = ZR*S1I + ZI*S1R
                            CC = C1/(1.0 + FID)
                            AIR_[oAIR] = AIR_[oAIR] + CC*(STR_[0]*ZR - STI_[0]*ZI)
                            AII_[oAII] = AII_[oAII] + CC*(STR_[0]*ZI + STI_[0]*ZR)
                        if KODE == 1:
                            return
                        zsqrt(_ZR, _ZI, (STR_, 0), (STI_, 0))
                        ZTAR = TTH*(ZR*STR_[0] - ZI*STI_[0])
                        ZTAI = TTH*(ZR*STI_[0] + ZI*STR_[0])
                        zexp(([ZTAR], 0), ([ZTAI], 0), (STR_, 0), (STI_, 0))
                        PTR = STR_[0]*AIR_[oAIR] - STI_[0]*AII_[oAII]
                        AII_[oAII] = STR_[0]*AII_[oAII] + STI_[0]*AIR_[oAIR]
                        AIR_[oAIR] = PTR
                        return
                    break
                if _j:
                    _j = 0; continue
            FNU = (1.0 + FID)/3.0
            K1 = i1mach(([15], 0))
            K2 = i1mach(([16], 0))
            R1M5 = d1mach(([5], 0))
            K = min(abs(K1), abs(K2))
            ELIM = 2.303*(K*R1M5 - 3.0)
            K1 = i1mach(([14], 0)) - 1
            AA = R1M5*K1
            DIG = min(AA, 18.0)
            AA = AA*2.303
            ALIM = ELIM + max(-AA, -41.45)
            RL = 1.2*DIG + 3.0
            ALAZ = log(AZ)
            AA = 0.5/TOL
            BB = i1mach(([9], 0))*0.5
            AA = min(AA, BB)
            AA = _pow(AA, TTH)
            if AZ > AA:
                IERR_[oIERR] = 4
                NZ_[oNZ] = 0
                return
            AA = sqrt(AA)
            if AZ > AA:
                IERR_[oIERR] = 3
            zsqrt(_ZR, _ZI, (CSQR_, 0), (CSQI_, 0))
            ZTAR = TTH*(ZR*CSQR_[0] - ZI*CSQI_[0])
            ZTAI = TTH*(ZR*CSQI_[0] + ZI*CSQR_[0])
            IFLAG = 0
            SFAC = 1.0
            AK = ZTAI
            if not ZR >= 0.0:
                BK = ZTAR
                CK = -abs(BK)
                ZTAR = CK
                ZTAI = AK
            if ZI == 0.0:
                if ZR > 0.0:
                    _p1 = 90
                    continue
                ZTAR = 0.0
                ZTAI = AK
            _p1 = 90
        if _p1 == 90:
            AA = ZTAR
            if not (AA >= 0.0 and ZR > 0.0):
                _p4 = 0
                while True:
                    if _p4 == 0:
                        if KODE != 2:
                            if AA > -ALIM:
                                _p4 = 100
                                continue
                            AA = -AA + 0.25*ALAZ
                            IFLAG = 1
                            SFAC = TOL
                            if AA > ELIM:
                                _p1 = 270
                                _j = 270
                                break
                        _p4 = 100
                    if _p4 == 100:
                        MR = 1
                        if ZI < 0.0:
                            MR = -1
                        zacai(([ZTAR], 0), ([ZTAI], 0), ([FNU], 0), _KODE, ([MR], 0), ([1], 0), (CYR, 0), (CYI, 0), (NN_, 0), ([RL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                        if NN_[0] < 0:
                            _p1 = 280
                            _j = 280
                            break
                        NZ_[oNZ] = NZ_[oNZ] + NN_[0]
                    break
                if _j:
                    _j = 0; continue
            else:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        if KODE != 2:
                            if AA < ALIM:
                                _p5 = 120
                                continue
                            AA = -AA - 0.25*ALAZ
                            IFLAG = 2
                            SFAC = 1.0/TOL
                            if AA < -ELIM:
                                NZ_[oNZ] = 1
                                AIR_[oAIR] = ZEROR
                                AII_[oAII] = ZEROI
                                return
                        _p5 = 120
                    if _p5 == 120:
                        zbknu(([ZTAR], 0), ([ZTAI], 0), ([FNU], 0), _KODE, ([1], 0), (CYR, 0), (CYI, 0), _NZ, ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                    break
            S1R = CYR[0]*COEF
            S1I = CYI[0]*COEF
            if IFLAG != 0:
                S1R = S1R*SFAC
                S1I = S1I*SFAC
                if ID == 1:
                    STR_[0] = -(S1R*ZR - S1I*ZI)
                    S1I = -(S1R*ZI + S1I*ZR)
                    S1R = STR_[0]
                    AIR_[oAIR] = S1R/SFAC
                    AII_[oAII] = S1I/SFAC
                    return
                STR_[0] = S1R*CSQR_[0] - S1I*CSQI_[0]
                S1I = S1R*CSQI_[0] + S1I*CSQR_[0]
                S1R = STR_[0]
                AIR_[oAIR] = S1R/SFAC
                AII_[oAII] = S1I/SFAC
                return
            if ID == 1:
                AIR_[oAIR] = -(ZR*S1R - ZI*S1I)
                AII_[oAII] = -(ZR*S1I + ZI*S1R)
                return
            AIR_[oAIR] = CSQR_[0]*S1R - CSQI_[0]*S1I
            AII_[oAII] = CSQR_[0]*S1I + CSQI_[0]*S1R
            return
        if _p1 == 170:
            AA = 1000.0*d1mach(([1], 0))
            S1R = ZEROR
            S1I = ZEROI
            if ID != 1:
                if not AZ <= AA:
                    S1R = C2*ZR
                    S1I = C2*ZI
                AIR_[oAIR] = C1 - S1R
                AII_[oAII] = -S1I
                return
            AIR_[oAIR] = -C2
            AII_[oAII] = 0.0
            AA = sqrt(AA)
            if not AZ <= AA:
                S1R = 0.5*(ZR*ZR - ZI*ZI)
                S1I = ZR*ZI
            AIR_[oAIR] = AIR_[oAIR] + C1*S1R
            AII_[oAII] = AII_[oAII] + C1*S1I
            return
        if _p1 == 270:
            NZ_[oNZ] = 0
            IERR_[oIERR] = 2
            return
        if _p1 == 280:
            if NN_[0] == -1:
                _p1 = 270
                continue
            NZ_[oNZ] = 0
            IERR_[oIERR] = 5
            return
        break
