from .._rt import log
from .r1mach import r1mach
from .xermsg import xermsg

EPS_ = [0.0]

def r9lgic(_A, _X, _ALX):
    """Compute the log complementary incomplete Gamma function for large X and for A .LE. X."""
    R9LGIC = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALX = _ALX[0][_ALX[1]]
    XPA = XMA = R = P = S = FK = T = 0.0
    K = 0
    if EPS_[0] == 0.0:
        EPS_[0] = 0.5*r1mach(([3], 0))
    XPA = X + 1.0 - A
    XMA = X - 1.0 - A
    R = 0.0
    P = 1.0
    S = P
    for K in range(1, 201):
        FK = float(K)
        T = FK*(A - FK)*(1.0 + R)
        R = -(T/((XMA + 2.0*FK)*(XPA + 2.0*FK) + T))
        P = R*P
        S = S + P
        if abs(P) < EPS_[0]*S:
            R9LGIC = A*ALX - X + log(S/XPA)
            return R9LGIC
    xermsg((['SLATEC'], 0), (['R9LGIC'], 0), (['NO CONVERGENCE IN 200 TERMS OF CONTINUED FRACTION'], 0), ([1], 0), ([2], 0))
    R9LGIC = A*ALX - X + log(S/XPA)
    return R9LGIC
