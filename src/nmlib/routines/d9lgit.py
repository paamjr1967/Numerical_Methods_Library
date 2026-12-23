from .._rt import log, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

EPS_ = [0.0]
SQEPS_ = [0.0]
FIRST_ = [True]

def d9lgit(_A, _X, _ALGAP1):
    """Compute the logarithm of Tricomi's incomplete Gamma function with Perron's continued fraction for large X and A .GE. X."""
    D9LGIT = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALGAP1 = _ALGAP1[0][_ALGAP1[1]]
    AX = A1X = FK = HSTAR = P = R = S = T = 0.0
    K = 0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                EPS_[0] = 0.5*d1mach(([3], 0))
                SQEPS_[0] = sqrt(d1mach(([4], 0)))
            FIRST_[0] = False
            if X <= 0.0 or A < X:
                xermsg((['SLATEC'], 0), (['D9LGIT'], 0), (['X SHOULD BE GT 0.0 AND LE A'], 0), ([2], 0), ([2], 0))
            AX = A + X
            A1X = AX + 1.0
            R = 0.0
            P = 1.0
            S = P
            for K in range(1, 201):
                FK = float(K)
                T = (A + FK)*X*(1.0 + R)
                R = T/((AX + FK)*(A1X + FK) - T)
                P = R*P
                S = S + P
                if abs(P) < EPS_[0]*S:
                    _p1 = 30
                    _j = 30
                    break
            if _j:
                _j = 0; continue
            xermsg((['SLATEC'], 0), (['D9LGIT'], 0), (['NO CONVERGENCE IN 200 TERMS OF CONTINUED FRACTION'], 0), ([3], 0), ([2], 0))
            _p1 = 30
        if _p1 == 30:
            HSTAR = 1.0 - X*S/A1X
            if HSTAR < SQEPS_[0]:
                xermsg((['SLATEC'], 0), (['D9LGIT'], 0), (['RESULT LESS THAN HALF PRECISION'], 0), ([1], 0), ([1], 0))
            D9LGIT = -X - ALGAP1 - log(HSTAR)
            return D9LGIT
        break
    return D9LGIT
