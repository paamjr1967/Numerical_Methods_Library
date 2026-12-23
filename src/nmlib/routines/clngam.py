from .._rt import _aint, _pow, cexp, clog, log, sqrt
from .c9lgmc import c9lgmc
from .carg import carg
from .clnrel import clnrel
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
PI = 3.141592653589793
SQ2PIL = 0.9189385332046728
BOUND_ = [0.0]
DXREL_ = [0.0]

def clngam(_ZIN):
    """Compute the logarithm of the absolute value of the Gamma function."""
    CLNGAM = complex(0.0, 0.0)
    ZIN = _ZIN[0][_ZIN[1]]
    Z = CORR = complex(0.0, 0.0)
    N = 0
    X = Y = CABSZ = ARGSUM = 0.0
    if FIRST_[0]:
        N = int(-(0.3*log(r1mach(([3], 0)))))
        BOUND_[0] = 0.1171*N*_pow(0.1*r1mach(([3], 0)), -(1.0/(2*N - 1)))
        DXREL_[0] = sqrt(r1mach(([4], 0)))
    FIRST_[0] = False
    Z = ZIN
    X = ZIN.real
    Y = ZIN.imag
    CORR = complex(0.0, 0.0)
    CABSZ = abs(Z)
    if X >= 0.0 and CABSZ > BOUND_[0]:
        CLNGAM = SQ2PIL + (Z - 0.5)*clog(Z) - Z + CORR + c9lgmc(([Z], 0))
        return CLNGAM
    if X < 0.0 and abs(Y) > BOUND_[0]:
        CLNGAM = SQ2PIL + (Z - 0.5)*clog(Z) - Z + CORR + c9lgmc(([Z], 0))
        return CLNGAM
    if not CABSZ < BOUND_[0]:
        if Y > 0.0:
            Z = Z.conjugate()
        CORR = cexp(-(complex(0.0, 2.0*PI)*Z))
        if CORR.real == 1.0 and CORR.imag == 0.0:
            xermsg((['SLATEC'], 0), (['CLNGAM'], 0), (['Z IS A NEGATIVE INTEGER'], 0), ([3], 0), ([2], 0))
        CLNGAM = SQ2PIL + 1.0 - complex(0.0, PI)*(Z - 0.5) - clnrel(([-CORR], 0)) + (Z - 0.5)*clog(1.0 - Z) - Z - c9lgmc(([1.0 - Z], 0))
        if Y > 0.0:
            CLNGAM = CLNGAM.conjugate()
        return CLNGAM
    if not (X >= -0.5 or abs(Y) > DXREL_[0]):
        if abs((Z - _aint(X - 0.5))/X) < DXREL_[0]:
            xermsg((['SLATEC'], 0), (['CLNGAM'], 0), (['ANSWER LT HALF PRECISION BECAUSE Z TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
    N = int(sqrt(BOUND_[0]*BOUND_[0] - Y*Y) - X + 1.0)
    ARGSUM = 0.0
    CORR = complex(1.0, 0.0)
    for I in range(1, N + 1):
        ARGSUM = ARGSUM + carg(([Z], 0))
        CORR = Z*CORR
        Z = 1.0 + Z
    if CORR.real == 0.0 and CORR.imag == 0.0:
        xermsg((['SLATEC'], 0), (['CLNGAM'], 0), (['Z IS A NEGATIVE INTEGER'], 0), ([3], 0), ([2], 0))
    CORR = -complex(log(abs(CORR)), ARGSUM)
    CLNGAM = SQ2PIL + (Z - 0.5)*clog(Z) - Z + CORR + c9lgmc(([Z], 0))
    return CLNGAM
