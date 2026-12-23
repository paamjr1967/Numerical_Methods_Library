from .._rt import exp, log, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NALGM_ = [0]
XBIG_ = [0.0]
XMAX_ = [0.0]
ALGMCS = [0.166638948045186, -1.38494817606e-05, 9.8108256e-09, -1.80912e-11, 6.22e-14, -3e-16]

def r9lgmc(_X):
    """Compute the log Gamma correction factor so that LOG(GAMMA(X)) = LOG(SQRT(2*PI)) + (X-.5)*LOG(X) - X + R9LGMC(X)."""
    R9LGMC = 0.0
    X = _X[0][_X[1]]
    if FIRST_[0]:
        NALGM_[0] = inits((ALGMCS, 0), ([6], 0), ([r1mach(([3], 0))], 0))
        XBIG_[0] = 1.0/sqrt(r1mach(([3], 0)))
        XMAX_[0] = exp(min(log(r1mach(([2], 0))/12.0), -log(12.0*r1mach(([1], 0)))))
    FIRST_[0] = False
    if X < 10.0:
        xermsg((['SLATEC'], 0), (['R9LGMC'], 0), (['X MUST BE GE 10'], 0), ([1], 0), ([2], 0))
    if X >= XMAX_[0]:
        R9LGMC = 0.0
        xermsg((['SLATEC'], 0), (['R9LGMC'], 0), (['X SO BIG R9LGMC UNDERFLOWS'], 0), ([2], 0), ([1], 0))
        return R9LGMC
    R9LGMC = 1.0/(12.0*X)
    if X < XBIG_[0]:
        R9LGMC = csevl(([2.0*(10.0/X)**2 - 1.0], 0), (ALGMCS, 0), (NALGM_, 0))/X
    return R9LGMC
