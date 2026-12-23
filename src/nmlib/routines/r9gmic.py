from .._rt import _imod, _sign, exp, log
from .alngam import alngam
from .r1mach import r1mach
from .xermsg import xermsg

EULER = 0.5772156649015329
EPS_ = [0.0]
BOT_ = [0.0]

def r9gmic(_A, _X, _ALX):
    """Compute the complementary incomplete Gamma function for A near a negative integer and for small X."""
    R9GMIC = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALX = _ALX[0][_ALX[1]]
    MA = M = K = MM1 = 0
    FM = TE = T = S = FKP1 = FK = SGNG = ALNG = 0.0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if EPS_[0] == 0.0:
                EPS_[0] = 0.5*r1mach(([3], 0))
            if BOT_[0] == 0.0:
                BOT_[0] = log(r1mach(([1], 0)))
            if A > 0.0:
                xermsg((['SLATEC'], 0), (['R9GMIC'], 0), (['A MUST BE NEAR A NEGATIVE INTEGER'], 0), ([2], 0), ([2], 0))
            if X <= 0.0:
                xermsg((['SLATEC'], 0), (['R9GMIC'], 0), (['X MUST BE GT ZERO'], 0), ([3], 0), ([2], 0))
            MA = int(A - 0.5)
            FM = float(-MA)
            M = -MA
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
            xermsg((['SLATEC'], 0), (['R9GMIC'], 0), (['NO CONVERGENCE IN 200 TERMS OF CONTINUED FRACTION'], 0), ([4], 0), ([2], 0))
            _p1 = 30
        if _p1 == 30:
            R9GMIC = -ALX - EULER + X*S/(FM + 1.0)
            if M == 0:
                return R9GMIC
            if M == 1:
                R9GMIC = -R9GMIC - 1.0 + 1.0/X
            if M == 1:
                return R9GMIC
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
                R9GMIC = R9GMIC + 1.0/K
            SGNG = 1.0
            if _imod(M, 2) == 1:
                SGNG = -1.0
            ALNG = log(R9GMIC) - alngam(([FM + 1.0], 0))
            R9GMIC = 0.0
            if ALNG > BOT_[0]:
                R9GMIC = SGNG*exp(ALNG)
            if S != 0.0:
                R9GMIC = R9GMIC + _sign(exp(-(FM*ALX) + log(abs(S)/FM)), S)
            if R9GMIC == 0.0 and S == 0.0:
                xermsg((['SLATEC'], 0), (['R9GMIC'], 0), (['RESULT UNDERFLOWS'], 0), ([1], 0), ([1], 0))
            return R9GMIC
        break
    return R9GMIC
