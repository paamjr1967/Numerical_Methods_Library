from .._rt import exp, log
from .dgamit import dgamit
from .dlngam import dlngam
from .xermsg import xermsg

def dgami(_A, _X):
    """Evaluate the incomplete Gamma function."""
    DGAMI = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    FACTOR = 0.0
    if A <= 0.0:
        xermsg((['SLATEC'], 0), (['DGAMI'], 0), (['A MUST BE GT ZERO'], 0), ([1], 0), ([2], 0))
    if X < 0.0:
        xermsg((['SLATEC'], 0), (['DGAMI'], 0), (['X MUST BE GE ZERO'], 0), ([2], 0), ([2], 0))
    DGAMI = 0.0
    if X == 0.0:
        return DGAMI
    FACTOR = exp(dlngam(_A) + A*log(X))
    DGAMI = FACTOR*dgamit(_A, _X)
    return DGAMI
