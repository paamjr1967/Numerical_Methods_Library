from .._rt import _pow, cexp, csqrt, log, sqrt
from .cacai import cacai
from .cbknu import cbknu
from .i1mach import i1mach
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
COEF = 0.18377629847393068
C1 = 0.3550280538878172
C2 = 0.2588194037928068
TTH = 0.6666666666666666

def cairy(_Z, _ID, _KODE, _AI, _NZ, _IERR):
    """Compute the Airy function Ai(z) or its derivative dAi/dz for complex argument z.  A scaling option is available to help avoid underflow and overflow."""
    Z = _Z[0][_Z[1]]
    ID = _ID[0][_ID[1]]
    KODE = _KODE[0][_KODE[1]]
    AI_, oAI = _AI
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    NN_ = [0]
    CSQ = S1 = S2 = TRM1 = TRM2 = ZTA = Z3 = complex(0.0, 0.0)
    AA = AD = AK = ALIM = ATRM = AZ = AZ3 = BK = CK = DIG = DK = D1 = 0.0
    D2 = ELIM = FID = FNU = RL = R1M5 = SFAC = TOL = ZI = ZR = Z3I = Z3R = 0.0
    BB = ALAZ = 0.0
    IFLAG = K = K1 = K2 = MR = 0
    CY = [complex(0.0, 0.0)]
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
                            AA = 1000.0*r1mach(([1], 0))
                            S1 = complex(0.0, 0.0)
                            if ID == 1:
                                AI_[oAI] = -complex(C2, 0.0)
                                AA = sqrt(AA)
                                if AZ > AA:
                                    S1 = Z*Z*complex(0.5, 0.0)
                                AI_[oAI] = AI_[oAI] + S1*complex(C1, 0.0)
                                return
                            if AZ > AA:
                                S1 = complex(C2, 0.0)*Z
                            AI_[oAI] = complex(C1, 0.0) - S1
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
                            AI_[oAI] = -(S2*complex(C2, 0.0))
                            if AZ > TOL:
                                AI_[oAI] = AI_[oAI] + Z*Z*S1*complex(C1/(1.0 + FID), 0.0)
                            if KODE == 1:
                                return
                            ZTA = Z*csqrt(Z)*complex(TTH, 0.0)
                            AI_[oAI] = AI_[oAI]*cexp(ZTA)
                            return
                        AI_[oAI] = S1*complex(C1, 0.0) - Z*S2*complex(C2, 0.0)
                        if KODE == 1:
                            return
                        ZTA = Z*csqrt(Z)*complex(TTH, 0.0)
                        AI_[oAI] = AI_[oAI]*cexp(ZTA)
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
            CSQ = csqrt(Z)
            ZTA = Z*CSQ*complex(TTH, 0.0)
            IFLAG = 0
            SFAC = 1.0
            ZI = Z.imag
            ZR = Z.real
            AK = ZTA.imag
            if not ZR >= 0.0:
                BK = ZTA.real
                CK = -abs(BK)
                ZTA = complex(CK, AK)
            if ZI == 0.0:
                if ZR > 0.0:
                    _p1 = 80
                    continue
                ZTA = complex(0.0, AK)
            _p1 = 80
        if _p1 == 80:
            AA = ZTA.real
            if not (AA >= 0.0 and ZR > 0.0):
                _p4 = 0
                while True:
                    if _p4 == 0:
                        if KODE != 2:
                            if AA > -ALIM:
                                _p4 = 90
                                continue
                            AA = -AA + 0.25*ALAZ
                            IFLAG = 1
                            SFAC = TOL
                            if AA > ELIM:
                                _p1 = 240
                                _j = 240
                                break
                        _p4 = 90
                    if _p4 == 90:
                        MR = 1
                        if ZI < 0.0:
                            MR = -1
                        cacai(([ZTA], 0), ([FNU], 0), _KODE, ([MR], 0), ([1], 0), (CY, 0), (NN_, 0), ([RL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                        if NN_[0] < 0:
                            _p1 = 250
                            _j = 250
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
                                _p5 = 110
                                continue
                            AA = -AA - 0.25*ALAZ
                            IFLAG = 2
                            SFAC = 1.0/TOL
                            if AA < -ELIM:
                                NZ_[oNZ] = 1
                                AI_[oAI] = complex(0.0, 0.0)
                                return
                        _p5 = 110
                    if _p5 == 110:
                        cbknu(([ZTA], 0), ([FNU], 0), _KODE, ([1], 0), (CY, 0), _NZ, ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                    break
            S1 = CY[0]*complex(COEF, 0.0)
            if IFLAG != 0:
                S1 = S1*complex(SFAC, 0.0)
                if ID == 1:
                    S1 = -(S1*Z)
                    AI_[oAI] = S1*complex(1.0/SFAC, 0.0)
                    return
                S1 = S1*CSQ
                AI_[oAI] = S1*complex(1.0/SFAC, 0.0)
                return
            if ID == 1:
                AI_[oAI] = -(Z*S1)
                return
            AI_[oAI] = CSQ*S1
            return
        if _p1 == 240:
            NZ_[oNZ] = 0
            IERR_[oIERR] = 2
            return
        if _p1 == 250:
            if NN_[0] == -1:
                _p1 = 240
                continue
            NZ_[oNZ] = 0
            IERR_[oIERR] = 5
            return
        break
