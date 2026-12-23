from .._rt import _aint, exp
from .dgamma import dgamma
from .dlgams import dlgams
from .xerclr import xerclr
from .xgetf import xgetf
from .xsetf import xsetf

def dgamr(_X):
    """Compute the reciprocal of the Gamma function."""
    DGAMR = 0.0
    X = _X[0][_X[1]]
    ALNGX_ = [0.0]
    SGNGX_ = [0.0]
    IROLD_ = [0]
    DGAMR = 0.0
    if X <= 0.0 and _aint(X) == X:
        return DGAMR
    xgetf((IROLD_, 0))
    xsetf(([1], 0))
    if abs(X) > 10.0:
        dlgams(_X, (ALNGX_, 0), (SGNGX_, 0))
        xerclr()
        xsetf((IROLD_, 0))
        DGAMR = SGNGX_[0]*exp(-ALNGX_[0])
        return DGAMR
    DGAMR = 1.0/dgamma(_X)
    xerclr()
    xsetf((IROLD_, 0))
    return DGAMR
