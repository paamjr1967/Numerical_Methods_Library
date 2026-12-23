from .xermsg import xermsg

def dplint(_N, _X, _Y, _C):
    """Produce the polynomial which interpolates a set of discrete data points."""
    N = _N[0][_N[1]]
    I = K = KM1 = 0
    DIF = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    if N <= 0:
        xermsg((['SLATEC'], 0), (['DPLINT'], 0), (['N IS ZERO OR NEGATIVE.'], 0), ([2], 0), ([1], 0))
        return
    C_[oC+1] = Y_[oY+1]
    if N == 1:
        return
    for K in range(2, N + 1):
        C_[oC+K] = Y_[oY+K]
        KM1 = K - 1
        for I in range(1, KM1 + 1):
            DIF = X_[oX+I] - X_[oX+K]
            if DIF == 0.0:
                xermsg((['SLATEC'], 0), (['DPLINT'], 0), (['THE ABSCISSAS ARE NOT DISTINCT.'], 0), ([2], 0), ([1], 0))
                return
            C_[oC+K] = (C_[oC+I] - C_[oC+K])/DIF
    return
