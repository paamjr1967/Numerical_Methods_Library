from .._rt import log
from .d1mach import d1mach
from .xermsg import xermsg

EPS_ = [0.0]

def d9lgic(_A, _X, _ALX):
    """Compute the log complementary incomplete Gamma function for large X and for A .LE. X."""
    D9LGIC = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALX = _ALX[0][_ALX[1]]
    FK = P = R = S = T = XMA = XPA = 0.0
    K = 0
    if EPS_[0] == 0.0:
        EPS_[0] = 0.5*d1mach(([3], 0))
    XPA = X + 1.0 - A
    XMA = X - 1.0 - A
    R = 0.0
    P = 1.0
    S = P
    for K in range(1, 301):
        FK = float(K)
        T = FK*(A - FK)*(1.0 + R)
        R = -(T/((XMA + 2.0*FK)*(XPA + 2.0*FK) + T))
        P = R*P
        S = S + P
        if abs(P) < EPS_[0]*S:
            D9LGIC = A*ALX - X + log(S/XPA)
            return D9LGIC
    xermsg((['SLATEC'], 0), (['D9LGIC'], 0), (['NO CONVERGENCE IN 300 TERMS OF CONTINUED FRACTION'], 0), ([1], 0), ([2], 0))
    D9LGIC = A*ALX - X + log(S/XPA)
    return D9LGIC
