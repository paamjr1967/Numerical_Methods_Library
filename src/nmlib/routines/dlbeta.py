from .._rt import log
from .d9lgmc import d9lgmc
from .dgamma import dgamma
from .dlngam import dlngam
from .dlnrel import dlnrel
from .xermsg import xermsg

SQ2PIL = 0.9189385332046728

def dlbeta(_A, _B):
    """Compute the natural logarithm of the complete Beta function."""
    DLBETA = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    P = Q = CORR = 0.0
    P = min(A, B)
    Q = max(A, B)
    if P <= 0.0:
        xermsg((['SLATEC'], 0), (['DLBETA'], 0), (['BOTH ARGUMENTS MUST BE GT ZERO'], 0), ([1], 0), ([2], 0))
    if P >= 10.0:
        CORR = d9lgmc(([P], 0)) + d9lgmc(([Q], 0)) - d9lgmc(([P + Q], 0))
        DLBETA = -(0.5*log(Q)) + SQ2PIL + CORR + (P - 0.5)*log(P/(P + Q)) + Q*dlnrel(([-(P/(P + Q))], 0))
        return DLBETA
    if Q >= 10.0:
        CORR = d9lgmc(([Q], 0)) - d9lgmc(([P + Q], 0))
        DLBETA = dlngam(([P], 0)) + CORR + P - P*log(P + Q) + (Q - 0.5)*dlnrel(([-(P/(P + Q))], 0))
        return DLBETA
    DLBETA = log(dgamma(([P], 0))*(dgamma(([Q], 0))/dgamma(([P + Q], 0))))
    return DLBETA
