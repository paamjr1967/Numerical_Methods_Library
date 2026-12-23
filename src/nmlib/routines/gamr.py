from .._rt import _aint, exp
from .algams import algams
from .gamma import gamma
from .xerclr import xerclr
from .xgetf import xgetf
from .xsetf import xsetf

def gamr(_X):
    """Compute the reciprocal of the Gamma function."""
    GAMR = 0.0
    X = _X[0][_X[1]]
    IROLD_ = [0]
    ALNGX_ = [0.0]
    SGNGX_ = [0.0]
    GAMR = 0.0
    if X <= 0.0 and _aint(X) == X:
        return GAMR
    xgetf((IROLD_, 0))
    xsetf(([1], 0))
    if abs(X) > 10.0:
        algams(_X, (ALNGX_, 0), (SGNGX_, 0))
        xerclr()
        xsetf((IROLD_, 0))
        GAMR = SGNGX_[0]*exp(-ALNGX_[0])
        return GAMR
    GAMR = 1.0/gamma(_X)
    xerclr()
    xsetf((IROLD_, 0))
    return GAMR
