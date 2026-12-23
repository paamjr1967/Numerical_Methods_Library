from .._rt import _idiv, atan, cos, sin
from .rffti import rffti

def costi(_N, _WSAVE):
    """Initialize a work array for COST."""
    N = _N[0][_N[1]]
    PI = DT = FK = 0.0
    NM1 = NP1 = NS2 = K = KC = 0
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N <= 3:
        return
    PI = 4.0*atan(1.0)
    NM1 = N - 1
    NP1 = N + 1
    NS2 = _idiv(N, 2)
    DT = PI/NM1
    FK = 0.0
    for K in range(2, NS2 + 1):
        KC = NP1 - K
        FK = FK + 1.0
        WSAVE_[oWSAVE+K] = 2.0*sin(FK*DT)
        WSAVE_[oWSAVE+KC] = 2.0*cos(FK*DT)
    rffti(([NM1], 0), (WSAVE_, oWSAVE+N+1))
    return
