from .._rt import exp

TWO = 2.0

def dfcn1(_IFLAG, _M, _N, _X, _FVEC, _FJAC, _LDFJAC):
    """Subsidiary to DNLS1Q."""
    IFLAG = _IFLAG[0][_IFLAG[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    FJAC = _FJAC[0][_FJAC[1]]
    LDFJAC = _LDFJAC[0][_LDFJAC[1]]
    TEMP = 0.0
    I = 0
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    if IFLAG != 1:
        return
    for I in range(1, M + 1):
        TEMP = float(I)
        FVEC_[oFVEC+I] = TWO + TWO*TEMP - exp(TEMP*X_[oX+1]) - exp(TEMP*X_[oX+2])
    return
