from .._rt import _idiv, _imod
from .rfftf import rfftf

def cosqf1(_N, _X, _W, _XH):
    """Compute the forward cosine transform with odd wave numbers."""
    N = _N[0][_N[1]]
    NS2 = NP2 = K = KC = MODN = I = 0
    XIM1 = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    XH_, oXH_ = _XH
    oXH = oXH_ - 1
    NS2 = _idiv(N + 1, 2)
    NP2 = N + 2
    for K in range(2, NS2 + 1):
        KC = NP2 - K
        XH_[oXH+K] = X_[oX+K] + X_[oX+KC]
        XH_[oXH+KC] = X_[oX+K] - X_[oX+KC]
    MODN = _imod(N, 2)
    if MODN == 0:
        XH_[oXH+NS2+1] = X_[oX+NS2+1] + X_[oX+NS2+1]
    for K in range(2, NS2 + 1):
        KC = NP2 - K
        X_[oX+K] = W_[oW+K-1]*XH_[oXH+KC] + W_[oW+KC-1]*XH_[oXH+K]
        X_[oX+KC] = W_[oW+K-1]*XH_[oXH+K] - W_[oW+KC-1]*XH_[oXH+KC]
    if MODN == 0:
        X_[oX+NS2+1] = W_[oW+NS2]*XH_[oXH+NS2+1]
    rfftf(_N, _X, _XH)
    for I in range(3, N + 1, 2):
        XIM1 = X_[oX+I-1] - X_[oX+I]
        X_[oX+I] = X_[oX+I-1] + X_[oX+I]
        X_[oX+I-1] = XIM1
    return
