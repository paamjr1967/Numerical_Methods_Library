from .dbspdr import dbspdr
from .dbspev import dbspev
from .xermsg import xermsg

def dbsppp(_T, _A, _N, _K, _LDC, _C, _XI, _LXI, _WORK):
    """Convert the B-representation of a B-spline to the piecewise polynomial (PP) form."""
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    LDC = _LDC[0][_LDC[1]]
    LXI_, oLXI = _LXI
    INEV_ = [0]
    ILEFT = NK = 0
    T_, oT_ = _T
    oT = oT_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    XI_, oXI_ = _XI
    oXI = oXI_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    if K < 1:
        xermsg((['SLATEC'], 0), (['DBSPPP'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if N < K:
        xermsg((['SLATEC'], 0), (['DBSPPP'], 0), (['N DOES NOT SATISFY N.GE.K'], 0), ([2], 0), ([1], 0))
        return
    if LDC < K:
        xermsg((['SLATEC'], 0), (['DBSPPP'], 0), (['LDC DOES NOT SATISFY LDC.GE.K'], 0), ([2], 0), ([1], 0))
        return
    dbspdr(_T, _A, _N, _K, _K, _WORK)
    LXI_[oLXI] = 0
    XI_[oXI+1] = T_[oT+K]
    INEV_[0] = 1
    NK = N*K + 1
    for ILEFT in range(K, N + 1):
        if T_[oT+ILEFT+1] != T_[oT+ILEFT]:
            LXI_[oLXI] = LXI_[oLXI] + 1
            XI_[oXI+LXI_[oLXI]+1] = T_[oT+ILEFT+1]
            dbspev(_T, (WORK_, oWORK+1), _N, _K, _K, (XI_, oXI+LXI_[oLXI]), (INEV_, 0), (C_, oC+LXI_[oLXI]*s1C+1), (WORK_, oWORK+NK))
    return
