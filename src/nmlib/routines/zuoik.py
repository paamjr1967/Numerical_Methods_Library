from .._rt import cos, exp, log, sin
from .d1mach import d1mach
from .zabs import zabs
from .zlog import zlog
from .zuchk import zuchk
from .zunhj import zunhj
from .zunik import zunik

AIC = 1.2655121234846454
ZEROI = 0.0
ZEROR = 0.0

def zuoik(_ZR, _ZI, _FNU, _KODE, _IKFLG, _N, _YR, _YI, _NUF, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESH, ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    IKFLG = _IKFLG[0][_IKFLG[1]]
    N = _N[0][_N[1]]
    NUF_, oNUF = _NUF
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    ARGI_ = [0.0]
    ARGR_ = [0.0]
    ASUMI_ = [0.0]
    ASUMR_ = [0.0]
    BSUMI_ = [0.0]
    BSUMR_ = [0.0]
    PHII_ = [0.0]
    PHIR_ = [0.0]
    STR_ = [0.0]
    STI_ = [0.0]
    SUMI_ = [0.0]
    SUMR_ = [0.0]
    ZETA1I_ = [0.0]
    ZETA1R_ = [0.0]
    ZETA2I_ = [0.0]
    ZETA2R_ = [0.0]
    IDUM_ = [0]
    INIT_ = [0]
    NW_ = [0]
    AARG = APHI = ASCLE = AX = AY = CZI = CZR = FNN = GNN = GNU = RCZ = ZBI = 0.0
    ZBR = ZNI = ZNR = ZRI = ZRR = 0.0
    I = IFORM = NN = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    CWRKI = [0.0]*16
    CWRKR = [0.0]*16
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NUF_[oNUF] = 0
            NN = N
            ZRR = ZR
            ZRI = ZI
            if not ZR >= 0.0:
                ZRR = -ZR
                ZRI = -ZI
            ZBR = ZRR
            ZBI = ZRI
            AX = abs(ZR)*1.7321
            AY = abs(ZI)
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
                zunik(([ZRR], 0), ([ZRI], 0), ([GNU], 0), _IKFLG, ([1], 0), _TOL, (INIT_, 0), (PHIR_, 0), (PHII_, 0), (ZETA1R_, 0), (ZETA1I_, 0), (ZETA2R_, 0), (ZETA2I_, 0), (SUMR_, 0), (SUMI_, 0), (CWRKR, 0), (CWRKI, 0))
                CZR = -ZETA1R_[0] + ZETA2R_[0]
                CZI = -ZETA1I_[0] + ZETA2I_[0]
            else:
                ZNR = ZRI
                ZNI = -ZRR
                if not ZI > 0.0:
                    ZNR = -ZNR
                zunhj(([ZNR], 0), ([ZNI], 0), ([GNU], 0), ([1], 0), _TOL, (PHIR_, 0), (PHII_, 0), (ARGR_, 0), (ARGI_, 0), (ZETA1R_, 0), (ZETA1I_, 0), (ZETA2R_, 0), (ZETA2I_, 0), (ASUMR_, 0), (ASUMI_, 0), (BSUMR_, 0), (BSUMI_, 0))
                CZR = -ZETA1R_[0] + ZETA2R_[0]
                CZI = -ZETA1I_[0] + ZETA2I_[0]
                AARG = zabs((ARGR_, 0), (ARGI_, 0))
            if KODE != 1:
                CZR = CZR - ZBR
                CZI = CZI - ZBI
            if IKFLG != 1:
                CZR = -CZR
                CZI = -CZI
            APHI = zabs((PHIR_, 0), (PHII_, 0))
            RCZ = CZR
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
                                _p1 = 130
                                _j = 130
                                break
                            RCZ = RCZ + log(APHI)
                            if IFORM == 2:
                                RCZ = RCZ - 0.25*log(AARG) - AIC
                            if RCZ > -ELIM:
                                _p2 = 110
                                continue
                        _p2 = 90
                    if _p2 == 90:
                        for I in range(1, NN + 1):
                            YR_[oYR+I] = ZEROR
                            YI_[oYI+I] = ZEROI
                        NUF_[oNUF] = NN
                        return
                    if _p2 == 110:
                        ASCLE = 1000.0*d1mach(([1], 0))/TOL
                        zlog((PHIR_, 0), (PHII_, 0), (STR_, 0), (STI_, 0), (IDUM_, 0))
                        CZR = CZR + STR_[0]
                        CZI = CZI + STI_[0]
                        if IFORM != 1:
                            zlog((ARGR_, 0), (ARGI_, 0), (STR_, 0), (STI_, 0), (IDUM_, 0))
                            CZR = CZR - 0.25*STR_[0] - AIC
                            CZI = CZI - 0.25*STI_[0]
                        AX = exp(RCZ)/TOL
                        AY = CZI
                        CZR = AX*cos(AY)
                        CZI = AX*sin(AY)
                        zuchk(([CZR], 0), ([CZI], 0), (NW_, 0), ([ASCLE], 0), _TOL)
                        if NW_[0] != 0:
                            _p2 = 90
                            continue
                    break
                if _j:
                    _j = 0; continue
            _p1 = 130
        if _p1 == 130:
            if IKFLG == 2:
                return
            if N == 1:
                return
            _p1 = 140
        if _p1 == 140:
            GNU = FNU + (NN - 1)
            if IFORM != 2:
                INIT_[0] = 0
                zunik(([ZRR], 0), ([ZRI], 0), ([GNU], 0), _IKFLG, ([1], 0), _TOL, (INIT_, 0), (PHIR_, 0), (PHII_, 0), (ZETA1R_, 0), (ZETA1I_, 0), (ZETA2R_, 0), (ZETA2I_, 0), (SUMR_, 0), (SUMI_, 0), (CWRKR, 0), (CWRKI, 0))
                CZR = -ZETA1R_[0] + ZETA2R_[0]
                CZI = -ZETA1I_[0] + ZETA2I_[0]
            else:
                zunhj(([ZNR], 0), ([ZNI], 0), ([GNU], 0), ([1], 0), _TOL, (PHIR_, 0), (PHII_, 0), (ARGR_, 0), (ARGI_, 0), (ZETA1R_, 0), (ZETA1I_, 0), (ZETA2R_, 0), (ZETA2I_, 0), (ASUMR_, 0), (ASUMI_, 0), (BSUMR_, 0), (BSUMI_, 0))
                CZR = -ZETA1R_[0] + ZETA2R_[0]
                CZI = -ZETA1I_[0] + ZETA2I_[0]
                AARG = zabs((ARGR_, 0), (ARGI_, 0))
            if KODE != 1:
                CZR = CZR - ZBR
                CZI = CZI - ZBI
            APHI = zabs((PHIR_, 0), (PHII_, 0))
            RCZ = CZR
            if not RCZ < -ELIM:
                if RCZ > -ALIM:
                    return
                RCZ = RCZ + log(APHI)
                if IFORM == 2:
                    RCZ = RCZ - 0.25*log(AARG) - AIC
                if RCZ > -ELIM:
                    _p1 = 190
                    continue
            _p1 = 180
        if _p1 == 180:
            YR_[oYR+NN] = ZEROR
            YI_[oYI+NN] = ZEROI
            NN = NN - 1
            NUF_[oNUF] = NUF_[oNUF] + 1
            if NN == 0:
                return
            _p1 = 140
            continue
        if _p1 == 190:
            ASCLE = 1000.0*d1mach(([1], 0))/TOL
            zlog((PHIR_, 0), (PHII_, 0), (STR_, 0), (STI_, 0), (IDUM_, 0))
            CZR = CZR + STR_[0]
            CZI = CZI + STI_[0]
            if IFORM != 1:
                zlog((ARGR_, 0), (ARGI_, 0), (STR_, 0), (STI_, 0), (IDUM_, 0))
                CZR = CZR - 0.25*STR_[0] - AIC
                CZI = CZI - 0.25*STI_[0]
            AX = exp(RCZ)/TOL
            AY = CZI
            CZR = AX*cos(AY)
            CZI = AX*sin(AY)
            zuchk(([CZR], 0), ([CZI], 0), (NW_, 0), ([ASCLE], 0), _TOL)
            if NW_[0] != 0:
                _p1 = 180
                continue
            return
        break
