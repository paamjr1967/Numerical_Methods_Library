from .._rt import log
from .alngam import alngam
from .alnrel import alnrel
from .gamma import gamma
from .r9lgmc import r9lgmc
from .xermsg import xermsg

SQ2PIL = 0.9189385332046728

def albeta(_A, _B):
    """Compute the natural logarithm of the complete Beta function."""
    ALBETA = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    P = Q = CORR = 0.0
    P = min(A, B)
    Q = max(A, B)
    if P <= 0.0:
        xermsg((['SLATEC'], 0), (['ALBETA'], 0), (['BOTH ARGUMENTS MUST BE GT ZERO'], 0), ([1], 0), ([2], 0))
    if P >= 10.0:
        CORR = r9lgmc(([P], 0)) + r9lgmc(([Q], 0)) - r9lgmc(([P + Q], 0))
        ALBETA = -(0.5*log(Q)) + SQ2PIL + CORR + (P - 0.5)*log(P/(P + Q)) + Q*alnrel(([-(P/(P + Q))], 0))
        return ALBETA
    if Q >= 10.0:
        CORR = r9lgmc(([Q], 0)) - r9lgmc(([P + Q], 0))
        ALBETA = alngam(([P], 0)) + CORR + P - P*log(P + Q) + (Q - 0.5)*alnrel(([-(P/(P + Q))], 0))
        return ALBETA
    ALBETA = log(gamma(([P], 0))*(gamma(([Q], 0))/gamma(([P + Q], 0))))
    return ALBETA
