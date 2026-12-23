from .imtql2 import imtql2
from .tqlrat import tqlrat
from .trbak3 import trbak3
from .tred3 import tred3
from .xermsg import xermsg

def sspev(_A, _N, _E, _V, _LDV, _WORK, _JOB, _INFO):
    """Compute the eigenvalues and, optionally, the eigenvectors of a real symmetric matrix stored in packed form."""
    N = _N[0][_N[1]]
    LDV = _LDV[0][_LDV[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    I = J = M = 0
    A_, oA_ = _A
    oA = oA_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    V_, oV_ = _V
    s1V = LDV
    oV = oV_ - s1V - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    if N > LDV:
        xermsg((['SLATEC'], 0), (['SSPEV'], 0), (['N .GT. LDV.'], 0), ([1], 0), ([1], 0))
    if N > LDV:
        return
    if N < 1:
        xermsg((['SLATEC'], 0), (['SSPEV'], 0), (['N .LT. 1'], 0), ([2], 0), ([1], 0))
    if N < 1:
        return
    E_[oE+1] = A_[oA+1]
    INFO_[oINFO] = 0
    if N == 1:
        return
    if JOB != 0:
        tred3(_N, ([1], 0), _A, _E, (WORK_, oWORK+1), (WORK_, oWORK+1))
        for I in range(1, N + 1):
            for J in range(1, N + 1):
                V_[oV+I+J*s1V] = 0.0
            V_[oV+I+I*s1V] = 1.0
        imtql2(_LDV, _N, _E, _WORK, _V, _INFO)
        M = N
        if INFO_[oINFO] != 0:
            M = INFO_[oINFO] - 1
        trbak3(_LDV, _N, ([1], 0), _A, ([M], 0), _V)
        return
    tred3(_N, ([1], 0), _A, _E, (WORK_, oWORK+1), (WORK_, oWORK+N+1))
    tqlrat(_N, _E, (WORK_, oWORK+N+1), _INFO)
    return
