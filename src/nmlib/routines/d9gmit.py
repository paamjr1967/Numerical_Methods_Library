from .._rt import _sign, exp, log
from .d1mach import d1mach
from .dlngam import dlngam
from .xermsg import xermsg

BOT_ = [0.0]
EPS_ = [0.0]
FIRST_ = [True]

def d9gmit(_A, _X, _ALGAP1, _SGNGAM, _ALX):
    """Compute Tricomi's incomplete Gamma function for small arguments."""
    D9GMIT = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALGAP1 = _ALGAP1[0][_ALGAP1[1]]
    SGNGAM = _SGNGAM[0][_SGNGAM[1]]
    ALX = _ALX[0][_ALX[1]]
    AE = AEPS = ALGS = ALG2 = FK = S = SGNG2 = T = TE = 0.0
    MA = K = M = 0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                EPS_[0] = 0.5*d1mach(([3], 0))
                BOT_[0] = log(d1mach(([1], 0)))
            FIRST_[0] = False
            if X <= 0.0:
                xermsg((['SLATEC'], 0), (['D9GMIT'], 0), (['X SHOULD BE GT 0'], 0), ([1], 0), ([2], 0))
            MA = int(A + 0.5)
            if A < 0.0:
                MA = int(A - 0.5)
            AEPS = A - MA
            AE = A
            if A < -0.5:
                AE = AEPS
            T = 1.0
            TE = AE
            S = T
            for K in range(1, 201):
                FK = float(K)
                TE = -(X*TE/FK)
                T = TE/(AE + FK)
                S = S + T
                if abs(T) < EPS_[0]*abs(S):
                    _p1 = 30
                    _j = 30
                    break
            if _j:
                _j = 0; continue
            xermsg((['SLATEC'], 0), (['D9GMIT'], 0), (['NO CONVERGENCE IN 200 TERMS OF TAYLOR-S SERIES'], 0), ([2], 0), ([2], 0))
            _p1 = 30
        if _p1 == 30:
            if A >= -0.5:
                ALGS = -ALGAP1 + log(S)
            if A >= -0.5:
                D9GMIT = exp(ALGS)
                return D9GMIT
            ALGS = -dlngam(([1.0 + AEPS], 0)) + log(S)
            S = 1.0
            M = -MA - 1
            if M != 0:
                T = 1.0
                for K in range(1, M + 1):
                    T = X*T/(AEPS - (M + 1 - K))
                    S = S + T
                    if abs(T) < EPS_[0]*abs(S):
                        _p1 = 50
                        _j = 50
                        break
                if _j:
                    _j = 0; continue
            _p1 = 50
        if _p1 == 50:
            D9GMIT = 0.0
            ALGS = -(MA*log(X)) + ALGS
            if S == 0.0 or AEPS == 0.0:
                D9GMIT = exp(ALGS)
                return D9GMIT
            SGNG2 = SGNGAM*_sign(1.0, S)
            ALG2 = -X - ALGAP1 + log(abs(S))
            if ALG2 > BOT_[0]:
                D9GMIT = SGNG2*exp(ALG2)
            if ALGS > BOT_[0]:
                D9GMIT = D9GMIT + exp(ALGS)
            return D9GMIT
        break
    return D9GMIT
