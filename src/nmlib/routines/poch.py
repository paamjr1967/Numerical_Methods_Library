from .._rt import _aint, _pow, cos, exp, log, sin
from .algams import algams
from .alnrel import alnrel
from .cot import cot
from .fac import fac
from .gamma import gamma
from .gamr import gamr
from .r9lgmc import r9lgmc
from .xermsg import xermsg

PI = 3.141592653589793

def poch(_A, _X):
    """Evaluate a generalization of Pochhammer's symbol."""
    POCH = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALNGAX_ = [0.0]
    SGNGAX_ = [0.0]
    ALNGA_ = [0.0]
    SGNGA_ = [0.0]
    AX = ABSAX = ABSA = B = 0.0
    N = I = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            AX = A + X
            if not AX > 0.0:
                if _aint(AX) != AX:
                    _p1 = 30
                    continue
                if A > 0.0 or _aint(A) != A:
                    xermsg((['SLATEC'], 0), (['POCH'], 0), (['A+X IS NON-POSITIVE INTEGER BUT A IS NOT'], 0), ([2], 0), ([2], 0))
                POCH = 1.0
                if X == 0.0:
                    return POCH
                N = int(X)
                if min(A + X, A) < -20.0:
                    POCH = _pow(-1.0, N)*exp((A - 0.5)*alnrel(([X/(A - 1.0)], 0)) + X*log(-A + 1.0 - X) - X + r9lgmc(([-A + 1.0], 0)) - r9lgmc(([-A - X + 1.0], 0)))
                    return POCH
                POCH = _pow(-1.0, N)*fac(([-int(A)], 0))/fac(([-int(A) - N], 0))
                return POCH
            _p1 = 30
        if _p1 == 30:
            POCH = 0.0
            if A <= 0.0 and _aint(A) == A:
                return POCH
            N = int(abs(X))
            if float(N) != X or N > 20:
                ABSAX = abs(A + X)
                ABSA = abs(A)
                if max(ABSAX, ABSA) > 20.0:
                    if abs(X) > 0.5*ABSA:
                        algams(([A + X], 0), (ALNGAX_, 0), (SGNGAX_, 0))
                        algams(_A, (ALNGA_, 0), (SGNGA_, 0))
                        POCH = SGNGAX_[0]*SGNGA_[0]*exp(ALNGAX_[0] - ALNGA_[0])
                        return POCH
                    B = A
                    if B < 0.0:
                        B = -A - X + 1.0
                    POCH = exp((B - 0.5)*alnrel(([X/B], 0)) + X*log(B + X) - X + r9lgmc(([B + X], 0)) - r9lgmc(([B], 0)))
                    if A < 0.0 and POCH != 0.0:
                        POCH = POCH/(cos(PI*X) + cot(([PI*A], 0))*sin(PI*X))
                    return POCH
                POCH = gamma(([A + X], 0))*gamr(_A)
                return POCH
            POCH = 1.0
            if N == 0:
                return POCH
            for I in range(1, N + 1):
                POCH = POCH*(A + I - 1)
            return POCH
        break
    return POCH
