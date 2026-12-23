from .._rt import cexp, clog, exp, sqrt
from .gamln import gamln
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
CTWO = complex(2.0, 0.0)
CZERO = complex(0.0, 0.0)

def cmlri(_Z, _FNU, _KODE, _N, _Y, _NZ, _TOL):
    """Subsidiary to CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    IDUM_ = [0]
    CK = CNORM = PT = P1 = P2 = RZ = SUM = complex(0.0, 0.0)
    ACK = AK = AP = AT = AZ = BK = FKAP = FKK = FLAM = FNF = RHO = RHO2 = 0.0
    SCLE = TFNF = TST = X = 0.0
    I = IAZ = IFNU = INU = ITIME = K = KK = KM = M = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            SCLE = 1000.0*r1mach(([1], 0))/TOL
            NZ_[oNZ] = 0
            AZ = abs(Z)
            X = Z.real
            IAZ = int(AZ)
            IFNU = int(FNU)
            INU = IFNU + N - 1
            AT = IAZ + 1.0
            CK = complex(AT, 0.0)/Z
            RZ = CTWO/Z
            P1 = CZERO
            P2 = CONE
            ACK = (AT + 1.0)/AZ
            RHO = ACK + sqrt(ACK*ACK - 1.0)
            RHO2 = RHO*RHO
            TST = (RHO2 + RHO2)/((RHO2 - 1.0)*(RHO - 1.0))
            TST = TST/TOL
            AK = AT
            _r2 = range(1, 81)
            for I in _r2:
                PT = P2
                P2 = P1 - CK*P2
                P1 = PT
                CK = CK + RZ
                AP = abs(P2)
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
                P1 = CZERO
                P2 = CONE
                AT = INU + 1.0
                CK = complex(AT, 0.0)/Z
                ACK = AT/AZ
                TST = sqrt(ACK/TOL)
                ITIME = 1
                _r3 = range(1, 81)
                for K in _r3:
                    PT = P2
                    P2 = P1 - CK*P2
                    P1 = PT
                    CK = CK + RZ
                    AP = abs(P2)
                    if not AP < TST:
                        if ITIME == 2:
                            _p1 = 40
                            _j = 40
                            break
                        ACK = abs(CK)
                        FLAM = ACK + sqrt(ACK*ACK - 1.0)
                        FKAP = AP/abs(P1)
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
            P1 = CZERO
            P2 = complex(SCLE, 0.0)
            FNF = FNU - IFNU
            TFNF = FNF + FNF
            BK = gamln(([FKK + TFNF + 1.0], 0), (IDUM_, 0)) - gamln(([FKK + 1.0], 0), (IDUM_, 0)) - gamln(([TFNF + 1.0], 0), (IDUM_, 0))
            BK = exp(BK)
            SUM = CZERO
            KM = KK - INU
            _r4 = range(1, KM + 1)
            for I in _r4:
                PT = P2
                P2 = P1 + complex(FKK + FNF, 0.0)*RZ*P2
                P1 = PT
                AK = 1.0 - TFNF/(FKK + TFNF)
                ACK = BK*AK
                SUM = SUM + complex(ACK + BK, 0.0)*P1
                BK = ACK
                FKK = FKK - 1.0
            else: I = _r4.start + len(_r4)*_r4.step
            Y_[oY+N] = P2
            if N != 1:
                _r5 = range(2, N + 1)
                for I in _r5:
                    PT = P2
                    P2 = P1 + complex(FKK + FNF, 0.0)*RZ*P2
                    P1 = PT
                    AK = 1.0 - TFNF/(FKK + TFNF)
                    ACK = BK*AK
                    SUM = SUM + complex(ACK + BK, 0.0)*P1
                    BK = ACK
                    FKK = FKK - 1.0
                    M = N - I + 1
                    Y_[oY+M] = P2
                else: I = _r5.start + len(_r5)*_r5.step
            if not IFNU <= 0:
                _r6 = range(1, IFNU + 1)
                for I in _r6:
                    PT = P2
                    P2 = P1 + complex(FKK + FNF, 0.0)*RZ*P2
                    P1 = PT
                    AK = 1.0 - TFNF/(FKK + TFNF)
                    ACK = BK*AK
                    SUM = SUM + complex(ACK + BK, 0.0)*P1
                    BK = ACK
                    FKK = FKK - 1.0
                else: I = _r6.start + len(_r6)*_r6.step
            PT = Z
            if KODE == 2:
                PT = PT - complex(X, 0.0)
            P1 = -(complex(FNF, 0.0)*clog(RZ)) + PT
            AP = gamln(([1.0 + FNF], 0), (IDUM_, 0))
            PT = P1 - complex(AP, 0.0)
            P2 = P2 + SUM
            AP = abs(P2)
            P1 = complex(1.0/AP, 0.0)
            CK = cexp(PT)*P1
            PT = P2.conjugate()*P1
            CNORM = CK*PT
            _r7 = range(1, N + 1)
            for I in _r7:
                Y_[oY+I] = Y_[oY+I]*CNORM
            else: I = _r7.start + len(_r7)*_r7.step
            return
        break
