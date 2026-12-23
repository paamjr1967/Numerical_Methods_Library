def sqjac2(_N, _X, _FVEC, _FJAC, _LDFJAC, _IFLAG):
    """Evaluate full Jacobian for SNSQE test."""
    N = _N[0][_N[1]]
    LDFJAC = _LDFJAC[0][_LDFJAC[1]]
    IFLAG = _IFLAG[0][_IFLAG[1]]
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FJAC_, oFJAC_ = _FJAC
    s1FJAC = LDFJAC
    oFJAC = oFJAC_ - s1FJAC - 1
    FJAC_[oFJAC+s1FJAC+1] = -1.0
    FJAC_[oFJAC+2*s1FJAC+1] = 0.0
    FJAC_[oFJAC+s1FJAC+2] = -(20.0*X_[oX+1])
    FJAC_[oFJAC+2*s1FJAC+2] = 10.0
    return
