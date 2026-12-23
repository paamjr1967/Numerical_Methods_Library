from .._rt import _pow, cos, csqrt, exp, log, sin, sqrt
from .cbinu import cbinu
from .i1mach import i1mach
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
COEF = 0.5773502691896257
C1 = 0.6149266274460007
C2 = 0.4482883573538264
PI = 3.141592653589793
TTH = 0.6666666666666666

def cbiry(_Z, _ID, _KODE, _BI, _IERR):
    """Compute the Airy function Bi(z) or its derivative dBi/dz for complex argument z.  A scaling option is available to help avoid overflow."""
    Z = _Z[0][_Z[1]]
    ID = _ID[0][_ID[1]]
    KODE = _KODE[0][_KODE[1]]
    BI_, oBI = _BI
    IERR_, oIERR = _IERR
    NZ_ = [0]
    CSQ = S1 = S2 = TRM1 = TRM2 = ZTA = Z3 = complex(0.0, 0.0)
    AA = AD = AK = ALIM = ATRM = AZ = AZ3 = BB = BK = CK = DIG = DK = 0.0
    D1 = D2 = ELIM = FID = FMR = FNU = FNUL = RL = R1M5 = SFAC = TOL = ZI = 0.0
    ZR = Z3I = Z3R = 0.0
    K = K1 = K2 = 0
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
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
            AZ = abs(Z)
            TOL = max(r1mach(([4], 0)), 1e-18)
            FID = float(ID)
            if not AZ > 1.0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        S1 = CONE
                        S2 = CONE
                        if AZ < TOL:
                            AA = C1*(1.0 - FID) + FID*C2
                            BI_[oBI] = complex(AA, 0.0)
                            return
                        AA = AZ*AZ
                        if not AA < TOL/AZ:
                            TRM1 = CONE
                            TRM2 = CONE
                            ATRM = 1.0
                            Z3 = Z*Z*Z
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
                            Z3R = Z3.real
                            Z3I = Z3.imag
                            _r3 = range(1, 26)
                            for K in _r3:
                                TRM1 = TRM1*complex(Z3R/D1, Z3I/D1)
                                S1 = S1 + TRM1
                                TRM2 = TRM2*complex(Z3R/D2, Z3I/D2)
                                S2 = S2 + TRM2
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
                        if ID == 1:
                            BI_[oBI] = S2*complex(C2, 0.0)
                            if AZ > TOL:
                                BI_[oBI] = BI_[oBI] + Z*Z*S1*complex(C1/(1.0 + FID), 0.0)
                            if KODE == 1:
                                return
                            ZTA = Z*csqrt(Z)*complex(TTH, 0.0)
                            AA = ZTA.real
                            AA = -abs(AA)
                            BI_[oBI] = BI_[oBI]*complex(exp(AA), 0.0)
                            return
                        BI_[oBI] = S1*complex(C1, 0.0) + Z*S2*complex(C2, 0.0)
                        if KODE == 1:
                            return
                        ZTA = Z*csqrt(Z)*complex(TTH, 0.0)
                        AA = ZTA.real
                        AA = -abs(AA)
                        BI_[oBI] = BI_[oBI]*complex(exp(AA), 0.0)
                        return
                    break
            FNU = (1.0 + FID)/3.0
            K1 = i1mach(([12], 0))
            K2 = i1mach(([13], 0))
            R1M5 = r1mach(([5], 0))
            K = min(abs(K1), abs(K2))
            ELIM = 2.303*(K*R1M5 - 3.0)
            K1 = i1mach(([11], 0)) - 1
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
            CSQ = csqrt(Z)
            ZTA = Z*CSQ*complex(TTH, 0.0)
            SFAC = 1.0
            ZI = Z.imag
            ZR = Z.real
            AK = ZTA.imag
            if not ZR >= 0.0:
                BK = ZTA.real
                CK = -abs(BK)
                ZTA = complex(CK, AK)
            if ZI == 0.0 and ZR <= 0.0:
                ZTA = complex(0.0, AK)
            AA = ZTA.real
            if KODE != 2:
                BB = abs(AA)
                if BB < ALIM:
                    _p1 = 80
                    continue
                BB = BB + 0.25*log(AZ)
                SFAC = TOL
                if BB > ELIM:
                    _p1 = 170
                    continue
            _p1 = 80
        if _p1 == 80:
            FMR = 0.0
            if not (AA >= 0.0 and ZR > 0.0):
                FMR = PI
                if ZI < 0.0:
                    FMR = -PI
                ZTA = -ZTA
            cbinu(([ZTA], 0), ([FNU], 0), _KODE, ([1], 0), (CY, 0), (NZ_, 0), ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
            if NZ_[0] < 0:
                _p1 = 180
                continue
            AA = FMR*FNU
            Z3 = complex(SFAC, 0.0)
            S1 = CY[0]*complex(cos(AA), sin(AA))*Z3
            FNU = (2.0 - FID)/3.0
            cbinu(([ZTA], 0), ([FNU], 0), _KODE, ([2], 0), (CY, 0), (NZ_, 0), ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
            CY[0] = CY[0]*Z3
            CY[1] = CY[1]*Z3
            S2 = CY[0]*complex(FNU + FNU, 0.0)/ZTA + CY[1]
            AA = FMR*(FNU - 1.0)
            S1 = (S1 + S2*complex(cos(AA), sin(AA)))*complex(COEF, 0.0)
            if ID == 1:
                S1 = Z*S1
                BI_[oBI] = S1*complex(1.0/SFAC, 0.0)
                return
            S1 = CSQ*S1
            BI_[oBI] = S1*complex(1.0/SFAC, 0.0)
            return
        if _p1 == 170:
            NZ_[0] = 0
            IERR_[oIERR] = 2
            return
        if _p1 == 180:
            if NZ_[0] == -1:
                _p1 = 170
                continue
            NZ_[0] = 0
            IERR_[oIERR] = 5
            return
        break
