def sqfcn2(_N, _X, _FVEC, _IFLAG):
    """Evaluate function used in SNSQE."""
    N = _N[0][_N[1]]
    IFLAG = _IFLAG[0][_IFLAG[1]]
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FVEC_[oFVEC+1] = 1.0 - X_[oX+1]
    FVEC_[oFVEC+2] = 10.0*(X_[oX+2] - X_[oX+1]**2)
    return
