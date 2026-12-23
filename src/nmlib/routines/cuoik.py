from .._rt import clog, cos, exp, log, sin
from .cuchk import cuchk
from .cunhj import cunhj
from .cunik import cunik
from .r1mach import r1mach

CZERO = complex(0.0, 0.0)
AIC = 1.2655121234846454

def cuoik(_Z, _FNU, _KODE, _IKFLG, _N, _Y, _NUF, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESH, CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    IKFLG = _IKFLG[0][_IKFLG[1]]
    N = _N[0][_N[1]]
    NUF_, oNUF = _NUF
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    ARG_ = [complex(0.0, 0.0)]
    ASUM_ = [complex(0.0, 0.0)]
    BSUM_ = [complex(0.0, 0.0)]
    PHI_ = [complex(0.0, 0.0)]
    SUM_ = [complex(0.0, 0.0)]
    ZETA1_ = [complex(0.0, 0.0)]
    ZETA2_ = [complex(0.0, 0.0)]
    INIT_ = [0]
    NW_ = [0]
    CZ = ZB = ZN = ZR = complex(0.0, 0.0)
    AARG = APHI = ASCLE = AX = AY = FNN = GNN = GNU = RCZ = X = YY = 0.0
    I = IFORM = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CWRK = [complex(0.0, 0.0)]*16
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NUF_[oNUF] = 0
            NN = N
            X = Z.real
            ZR = Z
            if X < 0.0:
                ZR = -Z
            ZB = ZR
            YY = ZR.imag
            AX = abs(X)*1.7321
            AY = abs(YY)
            IFORM = 1
            if AY > AX:
                IFORM = 2
            GNU = max(FNU, 1.0)
            if IKFLG != 1:
                FNN = float(NN)
                GNN = FNU + FNN - 1.0
                GNU = max(GNN, FNN)
            if IFORM != 2:
                INIT_[0] = 0
                cunik(([ZR], 0), ([GNU], 0), _IKFLG, ([1], 0), _TOL, (INIT_, 0), (PHI_, 0), (ZETA1_, 0), (ZETA2_, 0), (SUM_, 0), (CWRK, 0))
                CZ = -ZETA1_[0] + ZETA2_[0]
            else:
                ZN = -(ZR*complex(0.0, 1.0))
                if not YY > 0.0:
                    ZN = (-ZN).conjugate()
                cunhj(([ZN], 0), ([GNU], 0), ([1], 0), _TOL, (PHI_, 0), (ARG_, 0), (ZETA1_, 0), (ZETA2_, 0), (ASUM_, 0), (BSUM_, 0))
                CZ = -ZETA1_[0] + ZETA2_[0]
                AARG = abs(ARG_[0])
            if KODE == 2:
                CZ = CZ - ZB
            if IKFLG == 2:
                CZ = -CZ
            APHI = abs(PHI_[0])
            RCZ = CZ.real
            if RCZ > ELIM:
                NUF_[oNUF] = -1
                return
            if not RCZ < ALIM:
                RCZ = RCZ + log(APHI)
                if IFORM == 2:
                    RCZ = RCZ - 0.25*log(AARG) - AIC
                if RCZ > ELIM:
                    NUF_[oNUF] = -1
                    return
            else:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if not RCZ < -ELIM:
                            if RCZ > -ALIM:
                                _p1 = 100
                                _j = 100
                                break
                            RCZ = RCZ + log(APHI)
                            if IFORM == 2:
                                RCZ = RCZ - 0.25*log(AARG) - AIC
                            if RCZ > -ELIM:
                                _p2 = 80
                                continue
                        _p2 = 60
                    if _p2 == 60:
                        for I in range(1, NN + 1):
                            Y_[oY+I] = CZERO
                        NUF_[oNUF] = NN
                        return
                    if _p2 == 80:
                        ASCLE = 1000.0*r1mach(([1], 0))/TOL
                        CZ = CZ + clog(PHI_[0])
                        if IFORM != 1:
                            CZ = CZ - complex(0.25, 0.0)*clog(ARG_[0]) - complex(AIC, 0.0)
                        AX = exp(RCZ)/TOL
                        AY = CZ.imag
                        CZ = complex(AX, 0.0)*complex(cos(AY), sin(AY))
                        cuchk(([CZ], 0), (NW_, 0), ([ASCLE], 0), _TOL)
                        if NW_[0] == 1:
                            _p2 = 60
                            continue
                    break
                if _j:
                    _j = 0; continue
            _p1 = 100
        if _p1 == 100:
            if IKFLG == 2:
                return
            if N == 1:
                return
            _p1 = 110
        if _p1 == 110:
            GNU = FNU + (NN - 1)
            if IFORM != 2:
                INIT_[0] = 0
                cunik(([ZR], 0), ([GNU], 0), _IKFLG, ([1], 0), _TOL, (INIT_, 0), (PHI_, 0), (ZETA1_, 0), (ZETA2_, 0), (SUM_, 0), (CWRK, 0))
                CZ = -ZETA1_[0] + ZETA2_[0]
            else:
                cunhj(([ZN], 0), ([GNU], 0), ([1], 0), _TOL, (PHI_, 0), (ARG_, 0), (ZETA1_, 0), (ZETA2_, 0), (ASUM_, 0), (BSUM_, 0))
                CZ = -ZETA1_[0] + ZETA2_[0]
                AARG = abs(ARG_[0])
            if KODE == 2:
                CZ = CZ - ZB
            APHI = abs(PHI_[0])
            RCZ = CZ.real
            if not RCZ < -ELIM:
                if RCZ > -ALIM:
                    return
                RCZ = RCZ + log(APHI)
                if IFORM == 2:
                    RCZ = RCZ - 0.25*log(AARG) - AIC
                if RCZ > -ELIM:
                    _p1 = 150
                    continue
            _p1 = 140
        if _p1 == 140:
            Y_[oY+NN] = CZERO
            NN = NN - 1
            NUF_[oNUF] = NUF_[oNUF] + 1
            if NN == 0:
                return
            _p1 = 110
            continue
        if _p1 == 150:
            ASCLE = 1000.0*r1mach(([1], 0))/TOL
            CZ = CZ + clog(PHI_[0])
            if IFORM != 1:
                CZ = CZ - complex(0.25, 0.0)*clog(ARG_[0]) - complex(AIC, 0.0)
            AX = exp(RCZ)/TOL
            AY = CZ.imag
            CZ = complex(AX, 0.0)*complex(cos(AY), sin(AY))
            cuchk(([CZ], 0), (NW_, 0), ([ASCLE], 0), _TOL)
            if NW_[0] == 1:
                _p1 = 140
                continue
            return
        break
