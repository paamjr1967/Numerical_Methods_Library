from .._rt import cexp
from .cgamma import cgamma
from .clbeta import clbeta
from .gamlim import gamlim
from .xermsg import xermsg

XMAX_ = [0.0]

def cbeta(_A, _B):
    """Compute the complete Beta function."""
    CBETA = complex(0.0, 0.0)
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    XMIN_ = [0.0]
    XMAXT_ = [0.0]
    if XMAX_[0] == 0.0:
        gamlim((XMIN_, 0), (XMAXT_, 0))
        XMAX_[0] = XMAXT_[0]
    if A.real <= 0.0 or B.real <= 0.0:
        xermsg((['SLATEC'], 0), (['CBETA'], 0), (['REAL PART OF BOTH ARGUMENTS MUST BE GT 0'], 0), ([1], 0), ([2], 0))
    if A.real + B.real < XMAX_[0]:
        CBETA = cgamma(_A)*(cgamma(_B)/cgamma(([A + B], 0)))
    if A.real + B.real < XMAX_[0]:
        return CBETA
    CBETA = cexp(clbeta(_A, _B))
    return CBETA
