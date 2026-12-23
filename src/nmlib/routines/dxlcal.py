from .daxpy import daxpy
from .dcopy import dcopy
from .dhels import dhels

def dxlcal(_N, _LGMR, _X, _XL, _ZL, _HES, _MAXLP1, _Q, _V, _R0NRM, _WK, _SZ, _JSCAL, _JPRE, _MSOLVE, _NMSL, _RPAR, _IPAR, _NELT, _IA, _JA, _A, _ISYM):
    """Internal routine for DGMRES."""
    N_, oN = _N
    LGMR = _LGMR[0][_LGMR[1]]
    MAXLP1 = _MAXLP1[0][_MAXLP1[1]]
    R0NRM = _R0NRM[0][_R0NRM[1]]
    JSCAL = _JSCAL[0][_JSCAL[1]]
    JPRE = _JPRE[0][_JPRE[1]]
    NMSL_, oNMSL = _NMSL
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    I = K = LL = LLP1 = 0
    X_, oX_ = _X
    oX = oX_ - 1
    XL_, oXL_ = _XL
    oXL = oXL_ - 1
    ZL_, oZL_ = _ZL
    oZL = oZL_ - 1
    HES_, oHES_ = _HES
    s1HES = MAXLP1
    oHES = oHES_ - s1HES - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    V_, oV_ = _V
    s1V = N_[oN]
    oV = oV_ - s1V - 1
    WK_, oWK_ = _WK
    oWK = oWK_ - 1
    SZ_, oSZ_ = _SZ
    oSZ = oSZ_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    LL = LGMR
    LLP1 = LL + 1
    for K in range(1, LLP1 + 1):
        WK_[oWK+K] = 0.0
    WK_[oWK+1] = R0NRM
    dhels(_HES, _MAXLP1, ([LL], 0), _Q, _WK)
    for K in range(1, N_[oN] + 1):
        ZL_[oZL+K] = 0.0
    for I in range(1, LL + 1):
        daxpy(_N, (WK_, oWK+I), (V_, oV+I*s1V+1), ([1], 0), _ZL, ([1], 0))
    if JSCAL == 1 or JSCAL == 3:
        for K in range(1, N_[oN] + 1):
            ZL_[oZL+K] = ZL_[oZL+K]/SZ_[oSZ+K]
    if JPRE > 0:
        dcopy(_N, _ZL, ([1], 0), _WK, ([1], 0))
        _MSOLVE(_N, _WK, _ZL, _NELT, _IA, _JA, _A, _ISYM, _RPAR, _IPAR)
        NMSL_[oNMSL] = NMSL_[oNMSL] + 1
    for K in range(1, N_[oN] + 1):
        XL_[oXL+K] = X_[oX+K] + ZL_[oZL+K]
    return
