def cdpsc(_KSGN, _N, _NQ, _YH):
    """Subroutine CDPSC computes the predicted YH values by effectively multiplying the YH array by the Pascal triangle matrix when KSGN is +1, and performs the inverse function when KSGN is -1."""
    KSGN = _KSGN[0][_KSGN[1]]
    N = _N[0][_N[1]]
    NQ = _NQ[0][_NQ[1]]
    I = J = J1 = J2 = 0
    YH_, oYH_ = _YH
    s1YH = N
    oYH = oYH_ - s1YH - 1
    if KSGN > 0:
        for J1 in range(1, NQ + 1):
            for J2 in range(J1, NQ + 1):
                J = NQ - J2 + J1
                for I in range(1, N + 1):
                    YH_[oYH+I+J*s1YH] = YH_[oYH+I+J*s1YH] + YH_[oYH+I+(J + 1)*s1YH]
    else:
        for J1 in range(1, NQ + 1):
            for J2 in range(J1, NQ + 1):
                J = NQ - J2 + J1
                for I in range(1, N + 1):
                    YH_[oYH+I+J*s1YH] = YH_[oYH+I+J*s1YH] - YH_[oYH+I+(J + 1)*s1YH]
    return
