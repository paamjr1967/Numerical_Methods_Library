from .issgmr import issgmr
from .saxpy import saxpy
from .scopy import scopy
from .shels import shels
from .sheqr import sheqr
from .snrm2 import snrm2
from .sorth import sorth
from .srlcal import srlcal
from .sscal import sscal

def spigmr(_N, _R0, _SR, _SZ, _JSCAL, _MAXL, _MAXLP1, _KMP, _NRSTS, _JPRE, _MATVEC, _MSOLVE, _NMSL, _Z, _V, _HES, _Q, _LGMR, _RPAR, _IPAR, _WK, _DL, _RHOL, _NRMAX, _B, _BNRM, _X, _XL, _ITOL, _TOL, _NELT, _IA, _JA, _A, _ISYM, _IUNIT, _IFLAG, _ERR):
    """Internal routine for SGMRES."""
    N_, oN = _N
    JSCAL = _JSCAL[0][_JSCAL[1]]
    MAXL = _MAXL[0][_MAXL[1]]
    MAXLP1 = _MAXLP1[0][_MAXLP1[1]]
    KMP = _KMP[0][_KMP[1]]
    NRSTS = _NRSTS[0][_NRSTS[1]]
    JPRE = _JPRE[0][_JPRE[1]]
    NMSL_, oNMSL = _NMSL
    LGMR_, oLGMR = _LGMR
    RHOL_, oRHOL = _RHOL
    NRMAX = _NRMAX[0][_NRMAX[1]]
    BNRM = _BNRM[0][_BNRM[1]]
    ITOL = _ITOL[0][_ITOL[1]]
    TOL = _TOL[0][_TOL[1]]
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    IUNIT = _IUNIT[0][_IUNIT[1]]
    IFLAG_, oIFLAG = _IFLAG
    ERR_, oERR = _ERR
    SNORMW_ = [0.0]
    INFO_ = [0]
    C = DLNRM = PROD = R0NRM = RHO = S = TEM = 0.0
    I = I2 = IP1 = ITER = ITMAX = J = K = LL = LLP1 = 0
    R0_, oR0_ = _R0
    oR0 = oR0_ - 1
    SR_, oSR_ = _SR
    oSR = oSR_ - 1
    SZ_, oSZ_ = _SZ
    oSZ = oSZ_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    V_, oV_ = _V
    s1V = N_[oN]
    oV = oV_ - s1V - 1
    HES_, oHES_ = _HES
    s1HES = MAXLP1
    oHES = oHES_ - s1HES - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    WK_, oWK_ = _WK
    oWK = oWK_ - 1
    DL_, oDL_ = _DL
    oDL = oDL_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    XL_, oXL_ = _XL
    oXL = oXL_ - 1
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            for I in range(1, N_[oN] + 1):
                Z_[oZ+I] = 0.0
            IFLAG_[oIFLAG] = 0
            LGMR_[oLGMR] = 0
            NMSL_[oNMSL] = 0
            ITMAX = (NRMAX + 1)*MAXL
            if JPRE < 0 and NRSTS == 0:
                scopy(_N, _R0, ([1], 0), _WK, ([1], 0))
                _MSOLVE(_N, _WK, _R0, _NELT, _IA, _JA, _A, _ISYM, _RPAR, _IPAR)
                NMSL_[oNMSL] = NMSL_[oNMSL] + 1
            if (JSCAL == 2 or JSCAL == 3) and NRSTS == 0:
                for I in range(1, N_[oN] + 1):
                    V_[oV+I+s1V] = R0_[oR0+I]*SR_[oSR+I]
            else:
                for I in range(1, N_[oN] + 1):
                    V_[oV+I+s1V] = R0_[oR0+I]
            R0NRM = snrm2(_N, _V, ([1], 0))
            ITER = NRSTS*MAXL
            if issgmr(_N, _B, _X, _XL, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _NMSL, _ITOL, _TOL, ([ITMAX], 0), ([ITER], 0), _ERR, _IUNIT, (V_, oV+s1V+1), _Z, _WK, _RPAR, _IPAR, ([R0NRM], 0), _BNRM, _SR, _SZ, _JSCAL, _KMP, _LGMR, _MAXL, _MAXLP1, _V, _Q, (SNORMW_, 0), ([PROD], 0), ([R0NRM], 0), _HES, _JPRE) != 0:
                return
            TEM = 1.0/R0NRM
            sscal(_N, ([TEM], 0), (V_, oV+s1V+1), ([1], 0))
            for J in range(1, MAXL + 1):
                for I in range(1, MAXLP1 + 1):
                    HES_[oHES+I+J*s1HES] = 0.0
            PROD = 1.0
            _r2 = range(1, MAXL + 1)
            for LL in _r2:
                LGMR_[oLGMR] = LL
                if JSCAL == 1 or JSCAL == 3:
                    for I in range(1, N_[oN] + 1):
                        WK_[oWK+I] = V_[oV+I+LL*s1V]/SZ_[oSZ+I]
                else:
                    scopy(_N, (V_, oV+LL*s1V+1), ([1], 0), _WK, ([1], 0))
                if JPRE > 0:
                    _MSOLVE(_N, _WK, _Z, _NELT, _IA, _JA, _A, _ISYM, _RPAR, _IPAR)
                    NMSL_[oNMSL] = NMSL_[oNMSL] + 1
                    _MATVEC(_N, _Z, (V_, oV+(LL + 1)*s1V+1), _NELT, _IA, _JA, _A, _ISYM)
                else:
                    _MATVEC(_N, _WK, (V_, oV+(LL + 1)*s1V+1), _NELT, _IA, _JA, _A, _ISYM)
                if JPRE < 0:
                    scopy(_N, (V_, oV+(LL + 1)*s1V+1), ([1], 0), _WK, ([1], 0))
                    _MSOLVE(_N, _WK, (V_, oV+(LL + 1)*s1V+1), _NELT, _IA, _JA, _A, _ISYM, _RPAR, _IPAR)
                    NMSL_[oNMSL] = NMSL_[oNMSL] + 1
                if JSCAL == 2 or JSCAL == 3:
                    for I in range(1, N_[oN] + 1):
                        V_[oV+I+(LL + 1)*s1V] = V_[oV+I+(LL + 1)*s1V]*SR_[oSR+I]
                sorth((V_, oV+(LL + 1)*s1V+1), _V, _HES, _N, ([LL], 0), _MAXLP1, _KMP, (SNORMW_, 0))
                HES_[oHES+LL+LL*s1HES+1] = SNORMW_[0]
                sheqr(_HES, _MAXLP1, ([LL], 0), _Q, (INFO_, 0), ([LL], 0))
                if INFO_[0] == LL:
                    _p1 = 120
                    _j = 120
                    break
                PROD = PROD*Q_[oQ+2*LL]
                RHO = abs(PROD*R0NRM)
                if LL > KMP and KMP < MAXL:
                    if LL == KMP + 1:
                        scopy(_N, (V_, oV+s1V+1), ([1], 0), _DL, ([1], 0))
                        for I in range(1, KMP + 1):
                            IP1 = I + 1
                            I2 = I*2
                            S = Q_[oQ+I2]
                            C = Q_[oQ+I2-1]
                            for K in range(1, N_[oN] + 1):
                                DL_[oDL+K] = S*DL_[oDL+K] + C*V_[oV+K+IP1*s1V]
                    S = Q_[oQ+2*LL]
                    C = Q_[oQ+2*LL-1]/SNORMW_[0]
                    LLP1 = LL + 1
                    for K in range(1, N_[oN] + 1):
                        DL_[oDL+K] = S*DL_[oDL+K] + C*V_[oV+K+LLP1*s1V]
                    DLNRM = snrm2(_N, _DL, ([1], 0))
                    RHO = RHO*DLNRM
                RHOL_[oRHOL] = RHO
                ITER = NRSTS*MAXL + LGMR_[oLGMR]
                if issgmr(_N, _B, _X, _XL, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _NMSL, _ITOL, _TOL, ([ITMAX], 0), ([ITER], 0), _ERR, _IUNIT, _DL, _Z, _WK, _RPAR, _IPAR, _RHOL, _BNRM, _SR, _SZ, _JSCAL, _KMP, _LGMR, _MAXL, _MAXLP1, _V, _Q, (SNORMW_, 0), ([PROD], 0), ([R0NRM], 0), _HES, _JPRE) != 0:
                    _p1 = 200
                    _j = 200
                    break
                if LL == MAXL:
                    _p1 = 100
                    _j = 100
                    break
                TEM = 1.0/SNORMW_[0]
                sscal(_N, ([TEM], 0), (V_, oV+(LL + 1)*s1V+1), ([1], 0))
            else: LL = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            _p1 = 100
        if _p1 == 100:
            if RHO < R0NRM:
                _p1 = 150
                continue
            _p1 = 120
        if _p1 == 120:
            IFLAG_[oIFLAG] = 2
            for I in range(1, N_[oN] + 1):
                Z_[oZ+I] = 0.0
            return
        if _p1 == 150:
            IFLAG_[oIFLAG] = 1
            if NRMAX > 0:
                srlcal(_N, _KMP, _MAXL, _MAXL, _V, _Q, _DL, (SNORMW_, 0), ([PROD], 0), ([R0NRM], 0))
            _p1 = 200
        if _p1 == 200:
            LL = LGMR_[oLGMR]
            LLP1 = LL + 1
            for K in range(1, LLP1 + 1):
                R0_[oR0+K] = 0.0
            R0_[oR0+1] = R0NRM
            shels(_HES, _MAXLP1, ([LL], 0), _Q, _R0)
            for K in range(1, N_[oN] + 1):
                Z_[oZ+K] = 0.0
            for I in range(1, LL + 1):
                saxpy(_N, (R0_, oR0+I), (V_, oV+I*s1V+1), ([1], 0), _Z, ([1], 0))
            if JSCAL == 1 or JSCAL == 3:
                for I in range(1, N_[oN] + 1):
                    Z_[oZ+I] = Z_[oZ+I]/SZ_[oSZ+I]
            if JPRE > 0:
                scopy(_N, _Z, ([1], 0), _WK, ([1], 0))
                _MSOLVE(_N, _WK, _Z, _NELT, _IA, _JA, _A, _ISYM, _RPAR, _IPAR)
                NMSL_[oNMSL] = NMSL_[oNMSL] + 1
            return
        break
