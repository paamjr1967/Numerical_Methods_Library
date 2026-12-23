from .cpzero import cpzero

def rpzero(_N, _A, _R, _T, _IFLG, _S):
    """Find the zeros of a polynomial with real coefficients."""
    N = _N[0][_N[1]]
    IFLG_, oIFLG = _IFLG
    N1 = I = 0
    A_, oA_ = _A
    oA = oA_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    T_, oT_ = _T
    oT = oT_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    N1 = N + 1
    for I in range(1, N1 + 1):
        T_[oT+I] = complex(A_[oA+I], 0.0)
    cpzero(_N, _T, _R, (T_, oT+N+2), _IFLG, _S)
    return
