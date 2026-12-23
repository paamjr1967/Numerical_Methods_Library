from .._rt import _sign, log, sqrt
from .csevl import csevl
from .erfc import erfc
from .inits import inits
from .r1mach import r1mach

FIRST_ = [True]
SQRTPI = 1.772453850905516
NTERF_ = [0]
XBIG_ = [0.0]
SQEPS_ = [0.0]
ERFCS = [-0.049046121234691806, -0.14226120510371365, 0.010035582187599796, -0.000576876469976748, 
    2.7419931252196e-05, -1.104317550734e-06, 3.848875542e-08, -1.180858253e-09, 3.2334215e-11, 
    -7.99101e-13, 1.799e-14, -3.71e-16, 7e-18]

def erf(_X):
    """Compute the error function."""
    ERF = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTERF_[0] = inits((ERFCS, 0), ([13], 0), ([0.1*r1mach(([3], 0))], 0))
        XBIG_[0] = sqrt(-log(SQRTPI*r1mach(([3], 0))))
        SQEPS_[0] = sqrt(2.0*r1mach(([3], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 1.0:
        if Y <= XBIG_[0]:
            ERF = _sign(1.0 - erfc(([Y], 0)), X)
        if Y > XBIG_[0]:
            ERF = _sign(1.0, X)
        return ERF
    if Y <= SQEPS_[0]:
        ERF = 2.0*X/SQRTPI
    if Y > SQEPS_[0]:
        ERF = X*(1.0 + csevl(([2.0*(X*X) - 1.0], 0), (ERFCS, 0), (NTERF_, 0)))
    return ERF
