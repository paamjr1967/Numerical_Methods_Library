from .._rt import _idiv
from .cosqf import cosqf

def sinqf(_N, _X, _WSAVE):
    """Compute the forward sine transform with odd wave numbers."""
    N = _N[0][_N[1]]
    NS2 = K = KC = 0
    XHOLD = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N == 1:
        return
    NS2 = _idiv(N, 2)
    for K in range(1, NS2 + 1):
        KC = N - K
        XHOLD = X_[oX+K]
        X_[oX+K] = X_[oX+KC+1]
        X_[oX+KC+1] = XHOLD
    cosqf(_N, _X, _WSAVE)
    for K in range(2, N + 1, 2):
        X_[oX+K] = -X_[oX+K]
    return
