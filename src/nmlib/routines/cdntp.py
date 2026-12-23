from .._rt import _pow

def cdntp(_H, _K, _N, _NQ, _T, _TOUT, _YH, _Y):
    """Subroutine CDNTP interpolates the K-th derivative of Y at TOUT, using the data in the YH array.  If K has a value greater than NQ, the NQ-th derivative is calculated."""
    H = _H[0][_H[1]]
    K = _K[0][_K[1]]
    N = _N[0][_N[1]]
    NQ = _NQ[0][_NQ[1]]
    T = _T[0][_T[1]]
    TOUT = _TOUT[0][_TOUT[1]]
    I = J = JJ = KK = KUSED = 0
    FACTOR = R = 0.0
    YH_, oYH_ = _YH
    s1YH = N
    oYH = oYH_ - s1YH - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    if K == 0:
        for I in range(1, N + 1):
            Y_[oY+I] = YH_[oYH+I+(NQ + 1)*s1YH]
        R = (TOUT - T)/H
        for JJ in range(1, NQ + 1):
            J = NQ + 1 - JJ
            for I in range(1, N + 1):
                Y_[oY+I] = YH_[oYH+I+J*s1YH] + R*Y_[oY+I]
    else:
        KUSED = min(K, NQ)
        FACTOR = 1.0
        for KK in range(1, KUSED + 1):
            FACTOR = FACTOR*(NQ + 1 - KK)
        for I in range(1, N + 1):
            Y_[oY+I] = FACTOR*YH_[oYH+I+(NQ + 1)*s1YH]
        R = (TOUT - T)/H
        for JJ in range(KUSED + 1, NQ + 1):
            J = KUSED + 1 + NQ - JJ
            FACTOR = 1.0
            for KK in range(1, KUSED + 1):
                FACTOR = FACTOR*(J - KK)
            for I in range(1, N + 1):
                Y_[oY+I] = FACTOR*YH_[oYH+I+J*s1YH] + R*Y_[oY+I]
        for I in range(1, N + 1):
            Y_[oY+I] = Y_[oY+I]*_pow(H, -KUSED)
    return
