from .._rt import clog, cos, exp, log, sin
from .cuchk import cuchk

CZERO = complex(0.0, 0.0)

def ckscl(_ZR, _FNU, _N, _Y, _NZ, _RZ, _ASCLE, _TOL, _ELIM):
    """Subsidiary to CBKNU, CUNK1 and CUNK2"""
    ZR = _ZR[0][_ZR[1]]
    FNU = _FNU[0][_FNU[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RZ = _RZ[0][_RZ[1]]
    ASCLE = _ASCLE[0][_ASCLE[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    NW_ = [0]
    CK = CS = S1 = S2 = ZD = CELM = complex(0.0, 0.0)
    AA = ACS = AS = CSI = CSR = FN = XX = ZRI = ELM = ALAS = HELIM = 0.0
    I = IC = K = KK = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            IC = 0
            XX = ZR.real
            NN = min(2, N)
            for I in range(1, NN + 1):
                S1 = Y_[oY+I]
                CY[I-1] = S1
                AS = abs(S1)
                ACS = -XX + log(AS)
                NZ_[oNZ] = NZ_[oNZ] + 1
                Y_[oY+I] = CZERO
                if not ACS < -ELIM:
                    CS = -ZR + clog(S1)
                    CSR = CS.real
                    CSI = CS.imag
                    AA = exp(CSR)/TOL
                    CS = complex(AA, 0.0)*complex(cos(CSI), sin(CSI))
                    cuchk(([CS], 0), (NW_, 0), _ASCLE, _TOL)
                    if NW_[0] != 0:
                        continue
                    Y_[oY+I] = CS
                    NZ_[oNZ] = NZ_[oNZ] - 1
                    IC = I
            if N == 1:
                return
            if not IC > 1:
                Y_[oY+1] = CZERO
                NZ_[oNZ] = 2
            if N == 2:
                return
            if NZ_[oNZ] == 0:
                return
            FN = FNU + 1.0
            CK = complex(FN, 0.0)*RZ
            S1 = CY[0]
            S2 = CY[1]
            HELIM = 0.5*ELIM
            ELM = exp(-ELIM)
            CELM = complex(ELM, 0.0)
            ZRI = ZR.imag
            ZD = ZR
            for I in range(3, N + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        KK = I
                        CS = S2
                        S2 = CK*S2 + S1
                        S1 = CS
                        CK = CK + RZ
                        AS = abs(S2)
                        ALAS = log(AS)
                        ACS = -XX + ALAS
                        NZ_[oNZ] = NZ_[oNZ] + 1
                        Y_[oY+I] = CZERO
                        if not ACS < -ELIM:
                            CS = -ZD + clog(S2)
                            CSR = CS.real
                            CSI = CS.imag
                            AA = exp(CSR)/TOL
                            CS = complex(AA, 0.0)*complex(cos(CSI), sin(CSI))
                            cuchk(([CS], 0), (NW_, 0), _ASCLE, _TOL)
                            if NW_[0] != 0:
                                _p2 = 25
                                continue
                            Y_[oY+I] = CS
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
                            XX = XX - ELIM
                            S1 = S1*CELM
                            S2 = S2*CELM
                            ZD = complex(XX, ZRI)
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
            for K in range(1, NZ_[oNZ] + 1):
                Y_[oY+K] = CZERO
            return
        break
