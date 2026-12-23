from .._rt import exp, log
from .albeta import albeta
from .gamlim import gamlim
from .gamma import gamma
from .r1mach import r1mach
from .xermsg import xermsg

XMAX_ = [0.0]
ALNSML_ = [0.0]

def beta(_A, _B):
    """Compute the complete Beta function."""
    BETA = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    XMIN_ = [0.0]
    if ALNSML_[0] == 0.0:
        gamlim((XMIN_, 0), (XMAX_, 0))
        ALNSML_[0] = log(r1mach(([1], 0)))
    if A <= 0.0 or B <= 0.0:
        xermsg((['SLATEC'], 0), (['BETA'], 0), (['BOTH ARGUMENTS MUST BE GT 0'], 0), ([2], 0), ([2], 0))
    if A + B < XMAX_[0]:
        BETA = gamma(_A)*gamma(_B)/gamma(([A + B], 0))
    if A + B < XMAX_[0]:
        return BETA
    BETA = albeta(_A, _B)
    if BETA < ALNSML_[0]:
        xermsg((['SLATEC'], 0), (['BETA'], 0), (['A AND/OR B SO BIG BETA UNDERFLOWS'], 0), ([1], 0), ([2], 0))
    BETA = exp(BETA)
    return BETA
