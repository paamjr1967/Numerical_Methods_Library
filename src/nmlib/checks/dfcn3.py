from .._rt import exp

TWO = 2.0

def dfcn3(_IFLAG, _M, _N, _X, _FVEC, _FJROW, _NROW):
    """Subsidiary to DNLS1Q."""
    IFLAG = _IFLAG[0][_IFLAG[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    NROW = _NROW[0][_NROW[1]]
    TEMP = 0.0
    I = 0
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FJROW_, oFJROW_ = _FJROW
    oFJROW = oFJROW_ - 1
    if IFLAG == 0:
        return
    if IFLAG == 1:
        for I in range(1, M + 1):
            TEMP = float(I)
            FVEC_[oFVEC+I] = TWO + TWO*TEMP - exp(TEMP*X_[oX+1]) - exp(TEMP*X_[oX+2])
    else:
        if IFLAG != 3:
            return
        TEMP = float(NROW)
        FJROW_[oFJROW+1] = -(TEMP*exp(TEMP*X_[oX+1]))
        FJROW_[oFJROW+2] = -(TEMP*exp(TEMP*X_[oX+2]))
    return
