from .._rt import sqrt

def dvnrms(_N, _V, _W):
    """Subsidiary to DDEBDF"""
    DVNRMS = 0.0
    N = _N[0][_N[1]]
    I = 0
    SUM = 0.0
    V_, oV_ = _V
    oV = oV_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    SUM = 0.0
    for I in range(1, N + 1):
        SUM = SUM + (V_[oV+I]/W_[oW+I])**2
    DVNRMS = sqrt(SUM/N)
    return DVNRMS
