from .._rt import _drange, sqrt
from .d1mach import d1mach

ZERO = 0.0

def dfdjc1(_FCN, _N, _X, _FVEC, _FJAC, _LDFJAC, _IFLAG, _ML, _MU, _EPSFCN, _WA1, _WA2):
    """Subsidiary to DNSQ and DNSQE"""
    N_, oN = _N
    LDFJAC = _LDFJAC[0][_LDFJAC[1]]
    IFLAG_, oIFLAG = _IFLAG
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    EPSFCN = _EPSFCN[0][_EPSFCN[1]]
    I = J = K = MSUM = 0
    EPS = EPSMCH = H = TEMP = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FJAC_, oFJAC_ = _FJAC
    s1FJAC = LDFJAC
    oFJAC = oFJAC_ - s1FJAC - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    EPSMCH = d1mach(([4], 0))
    EPS = sqrt(max(EPSFCN, EPSMCH))
    MSUM = ML + MU + 1
    if MSUM < N_[oN]:
        for K in range(1, MSUM + 1):
            for J in _drange(K, N_[oN], MSUM):
                WA2_[oWA2+J] = X_[oX+J]
                H = EPS*abs(WA2_[oWA2+J])
                if H == ZERO:
                    H = EPS
                X_[oX+J] = WA2_[oWA2+J] + H
            _FCN(_N, _X, _WA1, _IFLAG)
            if IFLAG_[oIFLAG] < 0:
                return
            for J in _drange(K, N_[oN], MSUM):
                X_[oX+J] = WA2_[oWA2+J]
                H = EPS*abs(WA2_[oWA2+J])
                if H == ZERO:
                    H = EPS
                for I in range(1, N_[oN] + 1):
                    FJAC_[oFJAC+I+J*s1FJAC] = ZERO
                    if I >= J - MU and I <= J + ML:
                        FJAC_[oFJAC+I+J*s1FJAC] = (WA1_[oWA1+I] - FVEC_[oFVEC+I])/H
        return
    for J in range(1, N_[oN] + 1):
        TEMP = X_[oX+J]
        H = EPS*abs(TEMP)
        if H == ZERO:
            H = EPS
        X_[oX+J] = TEMP + H
        _FCN(_N, _X, _WA1, _IFLAG)
        if IFLAG_[oIFLAG] < 0:
            return
        X_[oX+J] = TEMP
        for I in range(1, N_[oN] + 1):
            FJAC_[oFJAC+I+J*s1FJAC] = (WA1_[oWA1+I] - FVEC_[oFVEC+I])/H
    return
