from .imtql2 import imtql2
from .tqlrat import tqlrat
from .tred1 import tred1
from .tred2 import tred2
from .xermsg import xermsg

def ssiev(_A, _LDA, _N, _E, _WORK, _JOB, _INFO):
    """Compute the eigenvalues and, optionally, the eigenvectors of a real symmetric matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    J = I = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    E_, oE_ = _E
    oE = oE_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    if N > LDA:
        xermsg((['SLATEC'], 0), (['SSIEV'], 0), (['N .GT. LDA.'], 0), ([1], 0), ([1], 0))
    if N > LDA:
        return
    if N < 1:
        xermsg((['SLATEC'], 0), (['SSIEV'], 0), (['N .LT. 1'], 0), ([2], 0), ([1], 0))
    if N < 1:
        return
    E_[oE+1] = A_[oA+s1A+1]
    INFO_[oINFO] = 0
    if N == 1:
        return
    for J in range(1, N + 1):
        for I in range(1, J + 1):
            A_[oA+J+I*s1A] = A_[oA+I+J*s1A]
    if JOB != 0:
        tred2(_LDA, _N, _A, _E, _WORK, _A)
        imtql2(_LDA, _N, _E, _WORK, _A, _INFO)
        return
    tred1(_LDA, _N, _A, _E, (WORK_, oWORK+1), (WORK_, oWORK+N+1))
    tqlrat(_N, _E, (WORK_, oWORK+N+1), _INFO)
    return
