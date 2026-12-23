from .._rt import _idiv, _imod
from .rfftb import rfftb

def cosqb1(_N, _X, _W, _XH):
    """Compute the unnormalized inverse of COSQF1."""
    N = _N[0][_N[1]]
    NS2 = NP2 = I = MODN = K = KC = 0
    XIM1 = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    XH_, oXH_ = _XH
    oXH = oXH_ - 1
    NS2 = _idiv(N + 1, 2)
    NP2 = N + 2
    for I in range(3, N + 1, 2):
        XIM1 = X_[oX+I-1] + X_[oX+I]
        X_[oX+I] = X_[oX+I] - X_[oX+I-1]
        X_[oX+I-1] = XIM1
    X_[oX+1] = X_[oX+1] + X_[oX+1]
    MODN = _imod(N, 2)
    if MODN == 0:
        X_[oX+N] = X_[oX+N] + X_[oX+N]
    rfftb(_N, _X, _XH)
    for K in range(2, NS2 + 1):
        KC = NP2 - K
        XH_[oXH+K] = W_[oW+K-1]*X_[oX+KC] + W_[oW+KC-1]*X_[oX+K]
        XH_[oXH+KC] = W_[oW+K-1]*X_[oX+K] - W_[oW+KC-1]*X_[oX+KC]
    if MODN == 0:
        X_[oX+NS2+1] = W_[oW+NS2]*(X_[oX+NS2+1] + X_[oX+NS2+1])
    for K in range(2, NS2 + 1):
        KC = NP2 - K
        X_[oX+K] = XH_[oXH+K] + XH_[oXH+KC]
        X_[oX+KC] = XH_[oXH+K] - XH_[oXH+KC]
    X_[oX+1] = X_[oX+1] + X_[oX+1]
    return
