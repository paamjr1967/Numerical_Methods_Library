from .._rt import _idiv, _sign, log
from .d1mach import d1mach
from .d9pak import d9pak
from .d9upak import d9upak

NITER_ = [0]
CBRT2 = [0.6299605249474366, 0.7937005259840998, 1.0, 1.2599210498948732, 1.5874010519681996]

def dcbrt(_X):
    """Compute the cube root."""
    DCBRT = 0.0
    X = _X[0][_X[1]]
    Y_ = [0.0]
    N_ = [0]
    CBRTSQ = Z = 0.0
    IXPNT = IREM = 0
    if NITER_[0] == 0:
        NITER_[0] = int(1.443*log(-(0.106*log(0.1*d1mach(([3], 0))))) + 1.0)
    DCBRT = 0.0
    if X == 0.0:
        return DCBRT
    d9upak(([abs(X)], 0), (Y_, 0), (N_, 0))
    IXPNT = _idiv(N_[0], 3)
    IREM = N_[0] - 3*IXPNT + 3
    Z = Y_[0]
    DCBRT = 0.439581 + Z*(0.928549 + Z*(-0.512653 + Z*0.144586))
    for ITER in range(1, NITER_[0] + 1):
        CBRTSQ = DCBRT*DCBRT
        DCBRT = DCBRT + (Y_[0] - DCBRT*CBRTSQ)/(3.0*CBRTSQ)
    DCBRT = d9pak(([CBRT2[IREM-1]*_sign(DCBRT, X)], 0), ([IXPNT], 0))
    return DCBRT
