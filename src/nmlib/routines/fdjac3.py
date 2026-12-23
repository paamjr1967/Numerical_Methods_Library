from .._rt import sqrt
from .r1mach import r1mach

ZERO = 0.0

def fdjac3(_FCN, _M, _N, _X, _FVEC, _FJAC, _LDFJAC, _IFLAG, _EPSFCN, _WA):
    """Subsidiary to SNLS1 and SNLS1E"""
    M_, oM = _M
    N_, oN = _N
    LDFJAC_, oLDFJAC = _LDFJAC
    IFLAG_, oIFLAG = _IFLAG
    EPSFCN = _EPSFCN[0][_EPSFCN[1]]
    I = J = 0
    EPS = EPSMCH = H = TEMP = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FJAC_, oFJAC_ = _FJAC
    s1FJAC = LDFJAC_[oLDFJAC]
    oFJAC = oFJAC_ - s1FJAC - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    EPSMCH = r1mach(([4], 0))
    EPS = sqrt(max(EPSFCN, EPSMCH))
    IFLAG_[oIFLAG] = 1
    for J in range(1, N_[oN] + 1):
        TEMP = X_[oX+J]
        H = EPS*abs(TEMP)
        if H == ZERO:
            H = EPS
        X_[oX+J] = TEMP + H
        _FCN(_IFLAG, _M, _N, _X, _WA, _FJAC, _LDFJAC)
        if IFLAG_[oIFLAG] < 0:
            return
        X_[oX+J] = TEMP
        for I in range(1, M_[oM] + 1):
            FJAC_[oFJAC+I+J*s1FJAC] = (WA_[oWA+I] - FVEC_[oFVEC+I])/H
    return
