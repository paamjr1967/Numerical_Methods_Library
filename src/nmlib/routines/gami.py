from .._rt import exp, log
from .alngam import alngam
from .gamit import gamit
from .xermsg import xermsg

def gami(_A, _X):
    """Evaluate the incomplete Gamma function."""
    GAMI = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    FACTOR = 0.0
    if A <= 0.0:
        xermsg((['SLATEC'], 0), (['GAMI'], 0), (['A MUST BE GT ZERO'], 0), ([1], 0), ([2], 0))
    if X < 0.0:
        xermsg((['SLATEC'], 0), (['GAMI'], 0), (['X MUST BE GE ZERO'], 0), ([2], 0), ([2], 0))
    GAMI = 0.0
    if X == 0.0:
        return GAMI
    FACTOR = exp(alngam(_A) + A*log(X))
    GAMI = FACTOR*gamit(_A, _X)
    return GAMI
