from .._rt import sqrt
from .daxpy import daxpy
from .ddot import ddot
from .dnrm2 import dnrm2

def dorth(_VNEW, _V, _HES, _N, _LL, _LDHES, _KMP, _SNORMW):
    """Internal routine for DGMRES."""
    N = _N[0][_N[1]]
    LL = _LL[0][_LL[1]]
    LDHES = _LDHES[0][_LDHES[1]]
    KMP = _KMP[0][_KMP[1]]
    SNORMW_, oSNORMW = _SNORMW
    ARG = SUMDSQ = TEM = VNRM = 0.0
    I = I0 = 0
    VNEW_, oVNEW_ = _VNEW
    oVNEW = oVNEW_ - 1
    V_, oV_ = _V
    s1V = N
    oV = oV_ - s1V - 1
    HES_, oHES_ = _HES
    s1HES = LDHES
    oHES = oHES_ - s1HES - 1
    VNRM = dnrm2(_N, _VNEW, ([1], 0))
    I0 = max(1, LL - KMP + 1)
    for I in range(I0, LL + 1):
        HES_[oHES+I+LL*s1HES] = ddot(_N, (V_, oV+I*s1V+1), ([1], 0), _VNEW, ([1], 0))
        TEM = -HES_[oHES+I+LL*s1HES]
        daxpy(_N, ([TEM], 0), (V_, oV+I*s1V+1), ([1], 0), _VNEW, ([1], 0))
    SNORMW_[oSNORMW] = dnrm2(_N, _VNEW, ([1], 0))
    if VNRM + 0.001*SNORMW_[oSNORMW] != VNRM:
        return
    SUMDSQ = 0.0
    for I in range(I0, LL + 1):
        TEM = -ddot(_N, (V_, oV+I*s1V+1), ([1], 0), _VNEW, ([1], 0))
        if HES_[oHES+I+LL*s1HES] + 0.001*TEM != HES_[oHES+I+LL*s1HES]:
            HES_[oHES+I+LL*s1HES] = HES_[oHES+I+LL*s1HES] - TEM
            daxpy(_N, ([TEM], 0), (V_, oV+I*s1V+1), ([1], 0), _VNEW, ([1], 0))
            SUMDSQ = SUMDSQ + TEM*TEM
    if SUMDSQ == 0.0:
        return
    ARG = max(0.0, SNORMW_[oSNORMW]*SNORMW_[oSNORMW] - SUMDSQ)
    SNORMW_[oSNORMW] = sqrt(ARG)
    return
