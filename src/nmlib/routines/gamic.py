from .._rt import _pow, _sign, exp, log, sqrt
from .algams import algams
from .alngam import alngam
from .r1mach import r1mach
from .r9gmic import r9gmic
from .r9gmit import r9gmit
from .r9lgic import r9lgic
from .r9lgit import r9lgit
from .xerclr import xerclr
from .xermsg import xermsg

FIRST_ = [True]
EPS_ = [0.0]
SQEPS_ = [0.0]
ALNEPS_ = [0.0]
BOT_ = [0.0]

def gamic(_A, _X):
    """Calculate the complementary incomplete Gamma function."""
    GAMIC = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALGAP1_ = [0.0]
    SGNGAM_ = [0.0]
    ALX = SGA = AEPS = FM = E = GSTAR = ALNGS = SGNGS = H = T = SGNG = 0.0
    MA = IZERO = 0
    if FIRST_[0]:
        EPS_[0] = 0.5*r1mach(([3], 0))
        SQEPS_[0] = sqrt(r1mach(([4], 0)))
        ALNEPS_[0] = -log(r1mach(([3], 0)))
        BOT_[0] = log(r1mach(([1], 0)))
    FIRST_[0] = False
    if X < 0.0:
        xermsg((['SLATEC'], 0), (['GAMIC'], 0), (['X IS NEGATIVE'], 0), ([2], 0), ([2], 0))
    if not X > 0.0:
        if A <= 0.0:
            xermsg((['SLATEC'], 0), (['GAMIC'], 0), (['X = 0 AND A LE 0 SO GAMIC IS UNDEFINED'], 0), ([3], 0), ([2], 0))
        GAMIC = exp(alngam(([A + 1.0], 0)) - log(A))
        return GAMIC
    ALX = log(X)
    SGA = 1.0
    if A != 0.0:
        SGA = _sign(1.0, A)
    MA = int(A + 0.5*SGA)
    AEPS = A - MA
    IZERO = 0
    if not X >= 1.0:
        _p1 = 0
        while True:
            if _p1 == 0:
                if not (A > 0.5 or abs(AEPS) > 0.001):
                    FM = float(-MA)
                    E = 2.0
                    if FM > 1.0:
                        E = 2.0*(FM + 2.0)/(FM*FM - 1.0)
                    E = E - ALX*_pow(X, -0.001)
                    if E*abs(AEPS) > EPS_[0]:
                        _p1 = 50
                        continue
                    GAMIC = r9gmic(_A, _X, ([ALX], 0))
                    return GAMIC
                _p1 = 50
            if _p1 == 50:
                algams(([A + 1.0], 0), (ALGAP1_, 0), (SGNGAM_, 0))
                GSTAR = r9gmit(_A, _X, (ALGAP1_, 0), (SGNGAM_, 0), ([ALX], 0))
                if GSTAR == 0.0:
                    IZERO = 1
                if GSTAR != 0.0:
                    ALNGS = log(abs(GSTAR))
                if GSTAR != 0.0:
                    SGNGS = _sign(1.0, GSTAR)
            break
    else:
        if A < X:
            GAMIC = exp(r9lgic(_A, _X, ([ALX], 0)))
        if A < X:
            return GAMIC
        SGNGAM_[0] = 1.0
        ALGAP1_[0] = alngam(([A + 1.0], 0))
        SGNGS = 1.0
        ALNGS = r9lgit(_A, _X, (ALGAP1_, 0))
    H = 1.0
    if IZERO != 1:
        T = A*ALX + ALNGS
        if T > ALNEPS_[0]:
            SGNG = -(SGNGS*SGA*SGNGAM_[0])
            T = T + ALGAP1_[0] - log(abs(A))
            if T < BOT_[0]:
                xerclr()
            GAMIC = SGNG*exp(T)
            return GAMIC
        if T > -ALNEPS_[0]:
            H = 1.0 - SGNGS*exp(T)
        if abs(H) < SQEPS_[0]:
            xerclr()
        if abs(H) < SQEPS_[0]:
            xermsg((['SLATEC'], 0), (['GAMIC'], 0), (['RESULT LT HALF PRECISION'], 0), ([1], 0), ([1], 0))
    SGNG = _sign(1.0, H)*SGA*SGNGAM_[0]
    T = log(abs(H)) + ALGAP1_[0] - log(abs(A))
    if T < BOT_[0]:
        xerclr()
    GAMIC = SGNG*exp(T)
    return GAMIC
