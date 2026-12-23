from .xermsg import xermsg

ZERO = 0.0

def dpchdf(_K, _X, _S, _IERR):
    """Computes divided differences for DPCHCE and DPCHSP"""
    DPCHDF = 0.0
    K = _K[0][_K[1]]
    IERR_, oIERR = _IERR
    I = J = 0
    VALUE = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    if K < 3:
        IERR_[oIERR] = -1
        xermsg((['SLATEC'], 0), (['DPCHDF'], 0), (['K LESS THAN THREE'], 0), _IERR, ([1], 0))
        DPCHDF = ZERO
        return DPCHDF
    for J in range(2, K):
        for I in range(1, K - J + 1):
            S_[oS+I] = (S_[oS+I+1] - S_[oS+I])/(X_[oX+I + J] - X_[oX+I])
    VALUE = S_[oS+1]
    for I in range(2, K):
        VALUE = S_[oS+I] + VALUE*(X_[oX+K] - X_[oX+I])
    IERR_[oIERR] = 0
    DPCHDF = VALUE
    return DPCHDF
