from .._rt import log
from .dei import dei
from .xermsg import xermsg

def dli(_X):
    """Compute the logarithmic integral."""
    DLI = 0.0
    X = _X[0][_X[1]]
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['DLI'], 0), (['LOG INTEGRAL UNDEFINED FOR X LE 0'], 0), ([1], 0), ([2], 0))
    if X == 1.0:
        xermsg((['SLATEC'], 0), (['DLI'], 0), (['LOG INTEGRAL UNDEFINED FOR X = 0'], 0), ([2], 0), ([2], 0))
    DLI = dei(([log(X)], 0))
    return DLI
