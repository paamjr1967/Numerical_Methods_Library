from .._rt import log, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

DLN2 = 0.6931471805599453
XMAX_ = [0.0]

def dacosh(_X):
    """Compute the arc hyperbolic cosine."""
    DACOSH = 0.0
    X = _X[0][_X[1]]
    if XMAX_[0] == 0.0:
        XMAX_[0] = 1.0/sqrt(d1mach(([3], 0)))
    if X < 1.0:
        xermsg((['SLATEC'], 0), (['DACOSH'], 0), (['X LESS THAN 1'], 0), ([1], 0), ([2], 0))
    if X < XMAX_[0]:
        DACOSH = log(X + sqrt(X*X - 1.0))
    if X >= XMAX_[0]:
        DACOSH = DLN2 + log(X)
    return DACOSH
