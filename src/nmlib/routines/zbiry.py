from .._rt import _pow, cos, exp, log, sin, sqrt
from .d1mach import d1mach
from .i1mach import i1mach
from .zabs import zabs
from .zbinu import zbinu
from .zdiv import zdiv
from .zsqrt import zsqrt

COEF = 0.5773502691896257
CONEI = 0.0
CONER = 1.0
C1 = 0.6149266274460007
C2 = 0.4482883573538264
PI = 3.141592653589793
TTH = 0.6666666666666666

def zbiry(_ZR, _ZI, _ID, _KODE, _BIR, _BII, _IERR):
    """Compute the Airy function Bi(z) or its derivative dBi/dz for complex argument z.  A scaling option is available to help avoid overflow."""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    ID = _ID[0][_ID[1]]
    KODE = _KODE[0][_KODE[1]]
    BIR_, oBIR = _BIR
    BII_, oBII = _BII
    IERR_, oIERR = _IERR
    CSQI_ = [0.0]
    CSQR_ = [0.0]
    STI_ = [0.0]
    STR_ = [0.0]
    NZ_ = [0]
    AA = AD = AK = ALIM = ATRM = AZ = AZ3 = BB = BK = CC = CK = DIG = 0.0
    DK = D1 = D2 = EAA = ELIM = FID = FMR = FNU = FNUL = RL = R1M5 = SFAC = 0.0
    S1I = S1R = S2I = S2R = TOL = TRM1I = TRM1R = TRM2I = TRM2R = ZTAI = ZTAR = Z3I = 0.0
    Z3R = 0.0
    K = K1 = K2 = 0
    CYI = [0.0, 0.0]
    CYR = [0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[0] = 0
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
                            AA = C1*(1.0 - FID) + FID*C2
                            BIR_[oBIR] = AA
                            BII_[oBII] = 0.0
                            return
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
                            BIR_[oBIR] = C1*S1R + C2*(ZR*S2R - ZI*S2I)
                            BII_[oBII] = C1*S1I + C2*(ZR*S2I + ZI*S2R)
                            if KODE == 1:
                                return
                            zsqrt(_ZR, _ZI, (STR_, 0), (STI_, 0))
                            ZTAR = TTH*(ZR*STR_[0] - ZI*STI_[0])
                            ZTAI = TTH*(ZR*STI_[0] + ZI*STR_[0])
                            AA = ZTAR
                            AA = -abs(AA)
                            EAA = exp(AA)
                            BIR_[oBIR] = BIR_[oBIR]*EAA
                            BII_[oBII] = BII_[oBII]*EAA
                            return
                        BIR_[oBIR] = S2R*C2
                        BII_[oBII] = S2I*C2
                        if not AZ <= TOL:
                            CC = C1/(1.0 + FID)
                            STR_[0] = S1R*ZR - S1I*ZI
                            STI_[0] = S1R*ZI + S1I*ZR
                            BIR_[oBIR] = BIR_[oBIR] + CC*(STR_[0]*ZR - STI_[0]*ZI)
                            BII_[oBII] = BII_[oBII] + CC*(STR_[0]*ZI + STI_[0]*ZR)
                        if KODE == 1:
                            return
                        zsqrt(_ZR, _ZI, (STR_, 0), (STI_, 0))
                        ZTAR = TTH*(ZR*STR_[0] - ZI*STI_[0])
                        ZTAI = TTH*(ZR*STI_[0] + ZI*STR_[0])
                        AA = ZTAR
                        AA = -abs(AA)
                        EAA = exp(AA)
                        BIR_[oBIR] = BIR_[oBIR]*EAA
                        BII_[oBII] = BII_[oBII]*EAA
                        return
                    break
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
            FNUL = 10.0 + 6.0*(DIG - 3.0)
            AA = 0.5/TOL
            BB = i1mach(([9], 0))*0.5
            AA = min(AA, BB)
            AA = _pow(AA, TTH)
            if AZ > AA:
                IERR_[oIERR] = 4
                NZ_[0] = 0
                return
            AA = sqrt(AA)
            if AZ > AA:
                IERR_[oIERR] = 3
            zsqrt(_ZR, _ZI, (CSQR_, 0), (CSQI_, 0))
            ZTAR = TTH*(ZR*CSQR_[0] - ZI*CSQI_[0])
            ZTAI = TTH*(ZR*CSQI_[0] + ZI*CSQR_[0])
            SFAC = 1.0
            AK = ZTAI
            if not ZR >= 0.0:
                BK = ZTAR
                CK = -abs(BK)
                ZTAR = CK
                ZTAI = AK
            if not (ZI != 0.0 or ZR > 0.0):
                ZTAR = 0.0
                ZTAI = AK
            AA = ZTAR
            if KODE != 2:
                BB = abs(AA)
                if BB < ALIM:
                    _p1 = 100
                    continue
                BB = BB + 0.25*log(AZ)
                SFAC = TOL
                if BB > ELIM:
                    _p1 = 190
                    continue
            _p1 = 100
        if _p1 == 100:
            FMR = 0.0
            if not (AA >= 0.0 and ZR > 0.0):
                FMR = PI
                if ZI < 0.0:
                    FMR = -PI
                ZTAR = -ZTAR
                ZTAI = -ZTAI
            zbinu(([ZTAR], 0), ([ZTAI], 0), ([FNU], 0), _KODE, ([1], 0), (CYR, 0), (CYI, 0), (NZ_, 0), ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
            if NZ_[0] < 0:
                _p1 = 200
                continue
            AA = FMR*FNU
            Z3R = SFAC
            STR_[0] = cos(AA)
            STI_[0] = sin(AA)
            S1R = (STR_[0]*CYR[0] - STI_[0]*CYI[0])*Z3R
            S1I = (STR_[0]*CYI[0] + STI_[0]*CYR[0])*Z3R
            FNU = (2.0 - FID)/3.0
            zbinu(([ZTAR], 0), ([ZTAI], 0), ([FNU], 0), _KODE, ([2], 0), (CYR, 0), (CYI, 0), (NZ_, 0), ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
            CYR[0] = CYR[0]*Z3R
            CYI[0] = CYI[0]*Z3R
            CYR[1] = CYR[1]*Z3R
            CYI[1] = CYI[1]*Z3R
            zdiv((CYR, 0), (CYI, 0), ([ZTAR], 0), ([ZTAI], 0), (STR_, 0), (STI_, 0))
            S2R = (FNU + FNU)*STR_[0] + CYR[1]
            S2I = (FNU + FNU)*STI_[0] + CYI[1]
            AA = FMR*(FNU - 1.0)
            STR_[0] = cos(AA)
            STI_[0] = sin(AA)
            S1R = COEF*(S1R + S2R*STR_[0] - S2I*STI_[0])
            S1I = COEF*(S1I + S2R*STI_[0] + S2I*STR_[0])
            if ID == 1:
                STR_[0] = ZR*S1R - ZI*S1I
                S1I = ZR*S1I + ZI*S1R
                S1R = STR_[0]
                BIR_[oBIR] = S1R/SFAC
                BII_[oBII] = S1I/SFAC
                return
            STR_[0] = CSQR_[0]*S1R - CSQI_[0]*S1I
            S1I = CSQR_[0]*S1I + CSQI_[0]*S1R
            S1R = STR_[0]
            BIR_[oBIR] = S1R/SFAC
            BII_[oBII] = S1I/SFAC
            return
        if _p1 == 190:
            IERR_[oIERR] = 2
            NZ_[0] = 0
            return
        if _p1 == 200:
            if NZ_[0] == -1:
                _p1 = 190
                continue
            NZ_[0] = 0
            IERR_[oIERR] = 5
            return
        break
