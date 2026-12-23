def ddscl(_HMAX, _N, _NQ, _RMAX, _H, _RC, _RH, _YH):
    """Subroutine DDSCL rescales the YH array whenever the step size is changed."""
    HMAX = _HMAX[0][_HMAX[1]]
    N = _N[0][_N[1]]
    NQ = _NQ[0][_NQ[1]]
    RMAX = _RMAX[0][_RMAX[1]]
    H_, oH = _H
    RC_, oRC = _RC
    RH_, oRH = _RH
    I = J = 0
    R1 = 0.0
    YH_, oYH_ = _YH
    s1YH = N
    oYH = oYH_ - s1YH - 1
    if H_[oH] < 1.0:
        RH_[oRH] = min(abs(H_[oH])*RH_[oRH], abs(H_[oH])*RMAX, HMAX)/abs(H_[oH])
    else:
        RH_[oRH] = min(RH_[oRH], RMAX, HMAX/abs(H_[oH]))
    R1 = 1.0
    for J in range(1, NQ + 1):
        R1 = R1*RH_[oRH]
        for I in range(1, N + 1):
            YH_[oYH+I+(J + 1)*s1YH] = YH_[oYH+I+(J + 1)*s1YH]*R1
    H_[oH] = H_[oH]*RH_[oRH]
    RC_[oRC] = RC_[oRC]*RH_[oRH]
    return
