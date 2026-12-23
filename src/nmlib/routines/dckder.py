from .._rt import log10, sqrt
from .d1mach import d1mach

FACTOR = 100.0
ONE = 1.0
ZERO = 0.0

def dckder(_M, _N, _X, _FVEC, _FJAC, _LDFJAC, _XP, _FVECP, _MODE, _ERR):
    """Check the gradients of M nonlinear functions in N variables, evaluated at a point X, for consistency with the functions themselves."""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LDFJAC = _LDFJAC[0][_LDFJAC[1]]
    MODE = _MODE[0][_MODE[1]]
    I = J = 0
    EPS = EPSF = EPSLOG = EPSMCH = TEMP = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FJAC_, oFJAC_ = _FJAC
    s1FJAC = LDFJAC
    oFJAC = oFJAC_ - s1FJAC - 1
    XP_, oXP_ = _XP
    oXP = oXP_ - 1
    FVECP_, oFVECP_ = _FVECP
    oFVECP = oFVECP_ - 1
    ERR_, oERR_ = _ERR
    oERR = oERR_ - 1
    EPSMCH = d1mach(([4], 0))
    EPS = sqrt(EPSMCH)
    if MODE == 2:
        EPSF = FACTOR*EPSMCH
        EPSLOG = log10(EPS)
        for I in range(1, M + 1):
            ERR_[oERR+I] = ZERO
        for J in range(1, N + 1):
            TEMP = abs(X_[oX+J])
            if TEMP == ZERO:
                TEMP = ONE
            for I in range(1, M + 1):
                ERR_[oERR+I] = ERR_[oERR+I] + TEMP*FJAC_[oFJAC+I+J*s1FJAC]
        for I in range(1, M + 1):
            TEMP = ONE
            if FVEC_[oFVEC+I] != ZERO and FVECP_[oFVECP+I] != ZERO and abs(FVECP_[oFVECP+I] - FVEC_[oFVEC+I]) >= EPSF*abs(FVEC_[oFVEC+I]):
                TEMP = EPS*abs((FVECP_[oFVECP+I] - FVEC_[oFVEC+I])/EPS - ERR_[oERR+I])/(abs(FVEC_[oFVEC+I]) + abs(FVECP_[oFVECP+I]))
            ERR_[oERR+I] = ONE
            if TEMP > EPSMCH and TEMP < EPS:
                ERR_[oERR+I] = (log10(TEMP) - EPSLOG)/EPSLOG
            if TEMP >= EPS:
                ERR_[oERR+I] = ZERO
        return
    for J in range(1, N + 1):
        TEMP = EPS*abs(X_[oX+J])
        if TEMP == ZERO:
            TEMP = EPS
        XP_[oXP+J] = X_[oX+J] + TEMP
    return
