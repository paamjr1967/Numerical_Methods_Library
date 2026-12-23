from .dpchst import dpchst

THREE = 3.0
ZERO = 0.0

def dpchci(_N, _H, _SLOPE, _D, _INCFD):
    """Set interior derivatives for DPCHIC"""
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    I = NLESS1 = 0
    DEL1 = DEL2 = DMAX = DMIN = DRAT1 = DRAT2 = HSUM = HSUMT3 = W1 = W2 = 0.0
    H_, oH_ = _H
    oH = oH_ - 1
    SLOPE_, oSLOPE_ = _SLOPE
    oSLOPE = oSLOPE_ - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    NLESS1 = N - 1
    DEL1 = SLOPE_[oSLOPE+1]
    if not NLESS1 > 1:
        D_[oD+s1D+1] = DEL1
        D_[oD+N*s1D+1] = DEL1
        return
    DEL2 = SLOPE_[oSLOPE+2]
    HSUM = H_[oH+1] + H_[oH+2]
    W1 = (H_[oH+1] + HSUM)/HSUM
    W2 = -(H_[oH+1]/HSUM)
    D_[oD+s1D+1] = W1*DEL1 + W2*DEL2
    if dpchst((D_, oD+s1D+1), ([DEL1], 0)) <= ZERO:
        D_[oD+s1D+1] = ZERO
    elif dpchst(([DEL1], 0), ([DEL2], 0)) < ZERO:
        DMAX = THREE*DEL1
        if abs(D_[oD+s1D+1]) > abs(DMAX):
            D_[oD+s1D+1] = DMAX
    for I in range(2, NLESS1 + 1):
        if I != 2:
            HSUM = H_[oH+I-1] + H_[oH+I]
            DEL1 = DEL2
            DEL2 = SLOPE_[oSLOPE+I]
        D_[oD+I*s1D+1] = ZERO
        if not dpchst(([DEL1], 0), ([DEL2], 0)) <= ZERO:
            HSUMT3 = HSUM + HSUM + HSUM
            W1 = (HSUM + H_[oH+I-1])/HSUMT3
            W2 = (HSUM + H_[oH+I])/HSUMT3
            DMAX = max(abs(DEL1), abs(DEL2))
            DMIN = min(abs(DEL1), abs(DEL2))
            DRAT1 = DEL1/DMAX
            DRAT2 = DEL2/DMAX
            D_[oD+I*s1D+1] = DMIN/(W1*DRAT1 + W2*DRAT2)
    W1 = -(H_[oH+N-1]/HSUM)
    W2 = (H_[oH+N-1] + HSUM)/HSUM
    D_[oD+N*s1D+1] = W1*DEL1 + W2*DEL2
    if dpchst((D_, oD+N*s1D+1), ([DEL2], 0)) <= ZERO:
        D_[oD+N*s1D+1] = ZERO
    elif dpchst(([DEL1], 0), ([DEL2], 0)) < ZERO:
        DMAX = THREE*DEL2
        if abs(D_[oD+N*s1D+1]) > abs(DMAX):
            D_[oD+N*s1D+1] = DMAX
    return
