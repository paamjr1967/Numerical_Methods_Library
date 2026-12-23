from .._rt import _aint, _pow, cos, exp, log, sin
from .d9lgmc import d9lgmc
from .dcot import dcot
from .dfac import dfac
from .dgamma import dgamma
from .dgamr import dgamr
from .dlgams import dlgams
from .dlnrel import dlnrel
from .xermsg import xermsg

PI = 3.141592653589793

def dpoch(_A, _X):
    """Evaluate a generalization of Pochhammer's symbol."""
    DPOCH = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALNGA_ = [0.0]
    ALNGAX_ = [0.0]
    SGNGA_ = [0.0]
    SGNGAX_ = [0.0]
    ABSA = ABSAX = AX = B = 0.0
    N = IA = I = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            AX = A + X
            if not AX > 0.0:
                if _aint(AX) != AX:
                    _p1 = 30
                    continue
                if A > 0.0 or _aint(A) != A:
                    xermsg((['SLATEC'], 0), (['DPOCH'], 0), (['A+X IS NON-POSITIVE INTEGER BUT A IS NOT'], 0), ([2], 0), ([2], 0))
                DPOCH = 1.0
                if X == 0.0:
                    return DPOCH
                N = int(X)
                if min(A + X, A) < -20.0:
                    DPOCH = _pow(-1.0, N)*exp((A - 0.5)*dlnrel(([X/(A - 1.0)], 0)) + X*log(-A + 1.0 - X) - X + d9lgmc(([-A + 1.0], 0)) - d9lgmc(([-A - X + 1.0], 0)))
                    return DPOCH
                IA = int(A)
                DPOCH = _pow(-1.0, N)*dfac(([-IA], 0))/dfac(([-IA - N], 0))
                return DPOCH
            _p1 = 30
        if _p1 == 30:
            DPOCH = 0.0
            if A <= 0.0 and _aint(A) == A:
                return DPOCH
            N = int(abs(X))
            if float(N) != X or N > 20:
                ABSAX = abs(A + X)
                ABSA = abs(A)
                if max(ABSAX, ABSA) > 20.0:
                    if abs(X) > 0.5*ABSA:
                        dlgams(([A + X], 0), (ALNGAX_, 0), (SGNGAX_, 0))
                        dlgams(_A, (ALNGA_, 0), (SGNGA_, 0))
                        DPOCH = SGNGAX_[0]*SGNGA_[0]*exp(ALNGAX_[0] - ALNGA_[0])
                        return DPOCH
                    B = A
                    if B < 0.0:
                        B = -A - X + 1.0
                    DPOCH = exp((B - 0.5)*dlnrel(([X/B], 0)) + X*log(B + X) - X + d9lgmc(([B + X], 0)) - d9lgmc(([B], 0)))
                    if A < 0.0 and DPOCH != 0.0:
                        DPOCH = DPOCH/(cos(PI*X) + dcot(([PI*A], 0))*sin(PI*X))
                    return DPOCH
                DPOCH = dgamma(([A + X], 0))*dgamr(_A)
                return DPOCH
            DPOCH = 1.0
            if N == 0:
                return DPOCH
            for I in range(1, N + 1):
                DPOCH = DPOCH*(A + I - 1)
            return DPOCH
        break
    return DPOCH
