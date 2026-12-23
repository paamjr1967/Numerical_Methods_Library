from .._rt import _aint, _sign, exp, log, sqrt
from .d1mach import d1mach
from .d9gmit import d9gmit
from .d9lgic import d9lgic
from .d9lgit import d9lgit
from .dgamr import dgamr
from .dlgams import dlgams
from .dlngam import dlngam
from .xerclr import xerclr
from .xermsg import xermsg

ALNEPS_ = [0.0]
BOT_ = [0.0]
SQEPS_ = [0.0]
FIRST_ = [True]

def dgamit(_A, _X):
    """Calculate Tricomi's form of the incomplete Gamma function."""
    DGAMIT = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ALGAP1_ = [0.0]
    SGNGAM_ = [0.0]
    AEPS = AINTA = ALNG = ALX = H = SGA = T = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                ALNEPS_[0] = -log(d1mach(([3], 0)))
                SQEPS_[0] = sqrt(d1mach(([4], 0)))
                BOT_[0] = log(d1mach(([1], 0)))
            FIRST_[0] = False
            if X < 0.0:
                xermsg((['SLATEC'], 0), (['DGAMIT'], 0), (['X IS NEGATIVE'], 0), ([2], 0), ([2], 0))
            if X != 0.0:
                ALX = log(X)
            SGA = 1.0
            if A != 0.0:
                SGA = _sign(1.0, A)
            AINTA = _aint(A + 0.5*SGA)
            AEPS = A - AINTA
            if not X > 0.0:
                DGAMIT = 0.0
                if AINTA > 0.0 or AEPS != 0.0:
                    DGAMIT = dgamr(([A + 1.0], 0))
                return DGAMIT
            if not X > 1.0:
                if A >= -0.5 or AEPS != 0.0:
                    dlgams(([A + 1.0], 0), (ALGAP1_, 0), (SGNGAM_, 0))
                DGAMIT = d9gmit(_A, _X, (ALGAP1_, 0), (SGNGAM_, 0), ([ALX], 0))
                return DGAMIT
            if not A < X:
                T = d9lgit(_A, _X, ([dlngam(([A + 1.0], 0))], 0))
                if T < BOT_[0]:
                    xerclr()
                DGAMIT = exp(T)
                return DGAMIT
            ALNG = d9lgic(_A, _X, ([ALX], 0))
            H = 1.0
            if not (AEPS == 0.0 and AINTA <= 0.0):
                dlgams(([A + 1.0], 0), (ALGAP1_, 0), (SGNGAM_, 0))
                T = log(abs(A)) + ALNG - ALGAP1_[0]
                if T > ALNEPS_[0]:
                    T = T - A*ALX
                    if T < BOT_[0]:
                        xerclr()
                    DGAMIT = -(SGA*SGNGAM_[0]*exp(T))
                    return DGAMIT
                if T > -ALNEPS_[0]:
                    H = 1.0 - SGA*SGNGAM_[0]*exp(T)
                if abs(H) > SQEPS_[0]:
                    _p1 = 50
                    continue
                xerclr()
                xermsg((['SLATEC'], 0), (['DGAMIT'], 0), (['RESULT LT HALF PRECISION'], 0), ([1], 0), ([1], 0))
            _p1 = 50
        if _p1 == 50:
            T = -(A*ALX) + log(abs(H))
            if T < BOT_[0]:
                xerclr()
            DGAMIT = _sign(exp(T), H)
            return DGAMIT
        break
    return DGAMIT
