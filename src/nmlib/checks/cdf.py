def cdf(_N, _T, _Y, _YP):
    """Quick check for SLATEC routines CDRIV1, CDRIV2 and CDRIV3."""
    N = _N[0][_N[1]]
    T = _T[0][_T[1]]
    ALFA = complex(0.0, 0.0)
    Y_, oY_ = _Y
    oY = oY_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    ALFA = Y_[oY+N+1]
    YP_[oYP+1] = 1.0 + ALFA*(Y_[oY+2] - Y_[oY+1]) - Y_[oY+1]*Y_[oY+3]
    YP_[oYP+2] = ALFA*(Y_[oY+1] - Y_[oY+2]) - Y_[oY+2]*Y_[oY+3]
    YP_[oYP+3] = 1.0 - Y_[oY+3]*(Y_[oY+1] + Y_[oY+2])
    return
