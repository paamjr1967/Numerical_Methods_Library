from .._rt import _idiv
from .ddot import ddot

def dbksol(_N, _A, _X):
    """Subsidiary to DBVSUP"""
    N = _N[0][_N[1]]
    J = K = M = NM1 = 0
    A_, oA_ = _A
    oA = oA_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    M = _idiv(N*(N + 1), 2)
    X_[oX+N] = X_[oX+N]*A_[oA+M]
    NM1 = N - 1
    if NM1 < 1:
        return
    for K in range(1, NM1 + 1):
        J = N - K
        M = M - K - 1
        X_[oX+J] = X_[oX+J]*A_[oA+M] - ddot(([K], 0), (A_, oA+M+1), ([1], 0), (X_, oX+J+1), ([1], 0))
    return
