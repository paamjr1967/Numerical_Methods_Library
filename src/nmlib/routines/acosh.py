from .._rt import log, sqrt
from .r1mach import r1mach
from .xermsg import xermsg

ALN2 = 0.6931471805599453
XMAX_ = [0.0]

def acosh(_X):
    """Compute the arc hyperbolic cosine."""
    ACOSH = 0.0
    X = _X[0][_X[1]]
    if XMAX_[0] == 0.0:
        XMAX_[0] = 1.0/sqrt(r1mach(([3], 0)))
    if X < 1.0:
        xermsg((['SLATEC'], 0), (['ACOSH'], 0), (['X LESS THAN 1'], 0), ([1], 0), ([2], 0))
    if X < XMAX_[0]:
        ACOSH = log(X + sqrt(X*X - 1.0))
    if X >= XMAX_[0]:
        ACOSH = ALN2 + log(X)
    return ACOSH
