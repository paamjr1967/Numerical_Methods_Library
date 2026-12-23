from .._rt import _idiv, _sign, log
from .r1mach import r1mach
from .r9pak import r9pak
from .r9upak import r9upak

NITER_ = [0]
CBRT2 = [0.6299605249474366, 0.7937005259840998, 1.0, 1.2599210498948732, 1.5874010519681994]

def cbrt(_X):
    """Compute the cube root."""
    CBRT = 0.0
    X = _X[0][_X[1]]
    Y_ = [0.0]
    N_ = [0]
    IXPNT = IREM = 0
    CBRTSQ = 0.0
    if NITER_[0] == 0:
        NITER_[0] = int(1.443*log(-(0.106*log(0.1*r1mach(([3], 0))))) + 1.0)
    CBRT = 0.0
    if X == 0.0:
        return CBRT
    r9upak(([abs(X)], 0), (Y_, 0), (N_, 0))
    IXPNT = _idiv(N_[0], 3)
    IREM = N_[0] - 3*IXPNT + 3
    CBRT = 0.439581 + Y_[0]*(0.928549 + Y_[0]*(-0.512653 + Y_[0]*0.144586))
    for ITER in range(1, NITER_[0] + 1):
        CBRTSQ = CBRT*CBRT
        CBRT = CBRT + (Y_[0] - CBRT*CBRTSQ)/(3.0*CBRTSQ)
    CBRT = r9pak(([CBRT2[IREM-1]*_sign(CBRT, X)], 0), ([IXPNT], 0))
    return CBRT
