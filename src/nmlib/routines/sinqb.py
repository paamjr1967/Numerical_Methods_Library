from .._rt import _idiv
from .cosqb import cosqb

def sinqb(_N, _X, _WSAVE):
    """Compute the unnormalized inverse of SINQF."""
    N = _N[0][_N[1]]
    NS2 = K = KC = 0
    XHOLD = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N > 1:
        NS2 = _idiv(N, 2)
        for K in range(2, N + 1, 2):
            X_[oX+K] = -X_[oX+K]
        cosqb(_N, _X, _WSAVE)
        for K in range(1, NS2 + 1):
            KC = N - K
            XHOLD = X_[oX+K]
            X_[oX+K] = X_[oX+KC+1]
            X_[oX+KC+1] = XHOLD
        return
    X_[oX+1] = 4.0*X_[oX+1]
    return
