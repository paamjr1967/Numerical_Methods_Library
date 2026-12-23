from .._rt import _aint, _sign, exp, log, sqrt
from .algams import algams
from .alngam import alngam
from .gamr import gamr
from .r1mach import r1mach
from .r9gmit import r9gmit
from .r9lgic import r9lgic
from .r9lgit import r9lgit
from .xerclr import xerclr
from .xermsg import xermsg

FIRST_ = [True]
ALNEPS_ = [0.0]
SQEPS_ = [0.0]
BOT_ = [0.0]

def gamit(_A, _X):
    """Calculate Tricomi's form of the incomplete Gamma function."""
    GAMIT = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALGAP1_ = [0.0]
    SGNGAM_ = [0.0]
    ALX = SGA = AINTA = AEPS = T = ALNG = H = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                ALNEPS_[0] = -log(r1mach(([3], 0)))
                SQEPS_[0] = sqrt(r1mach(([4], 0)))
                BOT_[0] = log(r1mach(([1], 0)))
            FIRST_[0] = False
            if X < 0.0:
                xermsg((['SLATEC'], 0), (['GAMIT'], 0), (['X IS NEGATIVE'], 0), ([2], 0), ([2], 0))
            if X != 0.0:
                ALX = log(X)
            SGA = 1.0
            if A != 0.0:
                SGA = _sign(1.0, A)
            AINTA = _aint(A + 0.5*SGA)
            AEPS = A - AINTA
            if not X > 0.0:
                GAMIT = 0.0
                if AINTA > 0.0 or AEPS != 0.0:
                    GAMIT = gamr(([A + 1.0], 0))
                return GAMIT
            if not X > 1.0:
                if A >= -0.5 or AEPS != 0.0:
                    algams(([A + 1.0], 0), (ALGAP1_, 0), (SGNGAM_, 0))
                GAMIT = r9gmit(_A, _X, (ALGAP1_, 0), (SGNGAM_, 0), ([ALX], 0))
                return GAMIT
            if not A < X:
                T = r9lgit(_A, _X, ([alngam(([A + 1.0], 0))], 0))
                if T < BOT_[0]:
                    xerclr()
                GAMIT = exp(T)
                return GAMIT
            ALNG = r9lgic(_A, _X, ([ALX], 0))
            H = 1.0
            if not (AEPS == 0.0 and AINTA <= 0.0):
                algams(([A + 1.0], 0), (ALGAP1_, 0), (SGNGAM_, 0))
                T = log(abs(A)) + ALNG - ALGAP1_[0]
                if T > ALNEPS_[0]:
                    T = T - A*ALX
                    if T < BOT_[0]:
                        xerclr()
                    GAMIT = -(SGA*SGNGAM_[0]*exp(T))
                    return GAMIT
                if T > -ALNEPS_[0]:
                    H = 1.0 - SGA*SGNGAM_[0]*exp(T)
                if abs(H) > SQEPS_[0]:
                    _p1 = 60
                    continue
                xerclr()
                xermsg((['SLATEC'], 0), (['GAMIT'], 0), (['RESULT LT HALF PRECISION'], 0), ([1], 0), ([1], 0))
            _p1 = 60
        if _p1 == 60:
            T = -(A*ALX) + log(abs(H))
            if T < BOT_[0]:
                xerclr()
            GAMIT = _sign(exp(T), H)
            return GAMIT
        break
    return GAMIT
