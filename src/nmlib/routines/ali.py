from .._rt import log
from .ei import ei
from .xermsg import xermsg

def ali(_X):
    """Compute the logarithmic integral."""
    ALI = 0.0
    X = _X[0][_X[1]]
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['ALI'], 0), (['LOG INTEGRAL UNDEFINED FOR X LE 0'], 0), ([1], 0), ([2], 0))
    if X == 1.0:
        xermsg((['SLATEC'], 0), (['ALI'], 0), (['LOG INTEGRAL UNDEFINED FOR X = 1'], 0), ([2], 0), ([2], 0))
    ALI = ei(([log(X)], 0))
    return ALI
