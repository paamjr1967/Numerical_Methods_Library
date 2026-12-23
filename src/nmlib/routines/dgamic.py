from .._rt import _aint, _pow, _sign, exp, log, sqrt
from .d1mach import d1mach
from .d9gmic import d9gmic
from .d9gmit import d9gmit
from .d9lgic import d9lgic
from .d9lgit import d9lgit
from .dlgams import dlgams
from .dlngam import dlngam
from .xerclr import xerclr
from .xermsg import xermsg

ALNEPS_ = [0.0]
BOT_ = [0.0]
EPS_ = [0.0]
SQEPS_ = [0.0]
FIRST_ = [True]

def dgamic(_A, _X):
    """Calculate the complementary incomplete Gamma function."""
    DGAMIC = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALGAP1_ = [0.0]
    SGNGAM_ = [0.0]
    AEPS = AINTA = ALNGS = ALX = E = GSTAR = H = SGA = SGNG = SGNGS = T = 0.0
    IZERO = 0
    if FIRST_[0]:
        EPS_[0] = 0.5*d1mach(([3], 0))
        SQEPS_[0] = sqrt(d1mach(([4], 0)))
        ALNEPS_[0] = -log(d1mach(([3], 0)))
        BOT_[0] = log(d1mach(([1], 0)))
    FIRST_[0] = False
    if X < 0.0:
        xermsg((['SLATEC'], 0), (['DGAMIC'], 0), (['X IS NEGATIVE'], 0), ([2], 0), ([2], 0))
    if not X > 0.0:
        if A <= 0.0:
            xermsg((['SLATEC'], 0), (['DGAMIC'], 0), (['X = 0 AND A LE 0 SO DGAMIC IS UNDEFINED'], 0), ([3], 0), ([2], 0))
        DGAMIC = exp(dlngam(([A + 1.0], 0)) - log(A))
        return DGAMIC
    ALX = log(X)
    SGA = 1.0
    if A != 0.0:
        SGA = _sign(1.0, A)
    AINTA = _aint(A + 0.5*SGA)
    AEPS = A - AINTA
    IZERO = 0
    if not X >= 1.0:
        _p1 = 0
        while True:
            if _p1 == 0:
                if not (A > 0.5 or abs(AEPS) > 0.001):
                    E = 2.0
                    if -AINTA > 1.0:
                        E = 2.0*(-AINTA + 2.0)/(AINTA*AINTA - 1.0)
                    E = E - ALX*_pow(X, -0.001)
                    if E*abs(AEPS) > EPS_[0]:
                        _p1 = 30
                        continue
                    DGAMIC = d9gmic(_A, _X, ([ALX], 0))
                    return DGAMIC
                _p1 = 30
            if _p1 == 30:
                dlgams(([A + 1.0], 0), (ALGAP1_, 0), (SGNGAM_, 0))
                GSTAR = d9gmit(_A, _X, (ALGAP1_, 0), (SGNGAM_, 0), ([ALX], 0))
                if GSTAR == 0.0:
                    IZERO = 1
                if GSTAR != 0.0:
                    ALNGS = log(abs(GSTAR))
                if GSTAR != 0.0:
                    SGNGS = _sign(1.0, GSTAR)
            break
    else:
        if A < X:
            DGAMIC = exp(d9lgic(_A, _X, ([ALX], 0)))
        if A < X:
            return DGAMIC
        SGNGAM_[0] = 1.0
        ALGAP1_[0] = dlngam(([A + 1.0], 0))
        SGNGS = 1.0
        ALNGS = d9lgit(_A, _X, (ALGAP1_, 0))
    H = 1.0
    if IZERO != 1:
        T = A*ALX + ALNGS
        if T > ALNEPS_[0]:
            SGNG = -(SGNGS*SGA*SGNGAM_[0])
            T = T + ALGAP1_[0] - log(abs(A))
            if T < BOT_[0]:
                xerclr()
            DGAMIC = SGNG*exp(T)
            return DGAMIC
        if T > -ALNEPS_[0]:
            H = 1.0 - SGNGS*exp(T)
        if abs(H) < SQEPS_[0]:
            xerclr()
        if abs(H) < SQEPS_[0]:
            xermsg((['SLATEC'], 0), (['DGAMIC'], 0), (['RESULT LT HALF PRECISION'], 0), ([1], 0), ([1], 0))
    SGNG = _sign(1.0, H)*SGA*SGNGAM_[0]
    T = log(abs(H)) + ALGAP1_[0] - log(abs(A))
    if T < BOT_[0]:
        xerclr()
    DGAMIC = SGNG*exp(T)
    return DGAMIC
