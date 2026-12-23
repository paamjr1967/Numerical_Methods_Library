from .._rt import atan, cos
from .rffti import rffti

def cosqi(_N, _WSAVE):
    """Initialize a work array for COSQF and COSQB."""
    N = _N[0][_N[1]]
    PIH = DT = FK = 0.0
    K = 0
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    PIH = 2.0*atan(1.0)
    DT = PIH/N
    FK = 0.0
    for K in range(1, N + 1):
        FK = FK + 1.0
        WSAVE_[oWSAVE+K] = cos(FK*DT)
    rffti(_N, (WSAVE_, oWSAVE+N+1))
    return
