from .._rt import _idiv, atan, sin
from .rffti import rffti

def sinti(_N, _WSAVE):
    """Initialize a work array for SINT."""
    N = _N[0][_N[1]]
    PI = DT = FK = 0.0
    NP1 = NS2 = KS = KF = K = 0
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N <= 1:
        return
    PI = 4.0*atan(1.0)
    NP1 = N + 1
    NS2 = _idiv(N, 2)
    DT = PI/NP1
    KS = N + 2
    KF = KS + NS2 - 1
    FK = 0.0
    for K in range(KS, KF + 1):
        FK = FK + 1.0
        WSAVE_[oWSAVE+K] = 2.0*sin(FK*DT)
    rffti(([NP1], 0), (WSAVE_, oWSAVE+KF+1))
    return
