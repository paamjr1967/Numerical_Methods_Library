from .._rt import _idiv
from .ddot import ddot

def dprvec(_M, _U, _V):
    """Subsidiary to DBVSUP"""
    DPRVEC = 0.0
    M = _M[0][_M[1]]
    N = NP = 0
    VP = 0.0
    U_, oU_ = _U
    oU = oU_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    N = _idiv(M, 2)
    NP = N + 1
    VP = ddot(([N], 0), (U_, oU+1), ([1], 0), (V_, oV+NP), ([1], 0))
    DPRVEC = ddot(([N], 0), (U_, oU+NP), ([1], 0), (V_, oV+1), ([1], 0)) - VP
    return DPRVEC
