from .._rt import _imod, _sign, exp, log
from .d1mach import d1mach
from .dlngam import dlngam
from .xermsg import xermsg

BOT_ = [0.0]
EPS_ = [0.0]
EULER = 0.5772156649015329
FIRST_ = [True]

def d9gmic(_A, _X, _ALX):
    """Compute the complementary incomplete Gamma function for A near a negative integer and X small."""
    D9GMIC = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALX = _ALX[0][_ALX[1]]
    ALNG = FK = FKP1 = FM = S = SGNG = T = TE = 0.0
    M = K = MM1 = 0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                EPS_[0] = 0.5*d1mach(([3], 0))
                BOT_[0] = log(d1mach(([1], 0)))
            FIRST_[0] = False
            if A > 0.0:
                xermsg((['SLATEC'], 0), (['D9GMIC'], 0), (['A MUST BE NEAR A NEGATIVE INTEGER'], 0), ([2], 0), ([2], 0))
            if X <= 0.0:
                xermsg((['SLATEC'], 0), (['D9GMIC'], 0), (['X MUST BE GT ZERO'], 0), ([3], 0), ([2], 0))
            M = int(-(A - 0.5))
            FM = float(M)
            TE = 1.0
            T = 1.0
            S = T
            for K in range(1, 201):
                FKP1 = float(K + 1)
                TE = -(X*TE/(FM + FKP1))
                T = TE/FKP1
                S = S + T
                if abs(T) < EPS_[0]*S:
                    _p1 = 30
                    _j = 30
                    break
            if _j:
                _j = 0; continue
            xermsg((['SLATEC'], 0), (['D9GMIC'], 0), (['NO CONVERGENCE IN 200 TERMS OF CONTINUED FRACTION'], 0), ([4], 0), ([2], 0))
            _p1 = 30
        if _p1 == 30:
            D9GMIC = -ALX - EULER + X*S/(FM + 1.0)
            if M == 0:
                return D9GMIC
            if M == 1:
                D9GMIC = -D9GMIC - 1.0 + 1.0/X
            if M == 1:
                return D9GMIC
            TE = FM
            T = 1.0
            S = T
            MM1 = M - 1
            for K in range(1, MM1 + 1):
                FK = float(K)
                TE = -(X*TE/FK)
                T = TE/(FM - FK)
                S = S + T
                if abs(T) < EPS_[0]*abs(S):
                    _p1 = 50
                    _j = 50
                    break
            if _j:
                _j = 0; continue
            _p1 = 50
        if _p1 == 50:
            for K in range(1, M + 1):
                D9GMIC = D9GMIC + 1.0/K
            SGNG = 1.0
            if _imod(M, 2) == 1:
                SGNG = -1.0
            ALNG = log(D9GMIC) - dlngam(([FM + 1.0], 0))
            D9GMIC = 0.0
            if ALNG > BOT_[0]:
                D9GMIC = SGNG*exp(ALNG)
            if S != 0.0:
                D9GMIC = D9GMIC + _sign(exp(-(FM*ALX) + log(abs(S)/FM)), S)
            if D9GMIC == 0.0 and S == 0.0:
                xermsg((['SLATEC'], 0), (['D9GMIC'], 0), (['RESULT UNDERFLOWS'], 0), ([1], 0), ([1], 0))
            return D9GMIC
        break
    return D9GMIC
