from .._rt import _sign, log, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach

FIRST_ = [True]
ALN2 = 0.6931471805599453
NTERMS_ = [0]
XMAX_ = [0.0]
SQEPS_ = [0.0]
ASNHCS = [-0.12820039911738185, -0.05881176118995177, 0.004727465432212481, -0.000493836316265361, 
    5.8506207058557e-05, -7.466998328931e-06, 1.001169358355e-06, -1.39035438587e-07, 1.9823169483e-08, 
    -2.884746841e-09, 4.26729654e-10, -6.3976084e-11, 9.699168e-12, -1.484427e-12, 2.29037e-13, -3.5588e-14, 
    5.563e-15, -8.74e-16, 1.38e-16, -2.1e-17]

def asinh(_X):
    """Compute the arc hyperbolic sine."""
    ASINH = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTERMS_[0] = inits((ASNHCS, 0), ([20], 0), ([0.1*r1mach(([3], 0))], 0))
        SQEPS_[0] = sqrt(r1mach(([3], 0)))
        XMAX_[0] = 1.0/SQEPS_[0]
    FIRST_[0] = False
    Y = abs(X)
    if Y > 1.0:
        if Y < XMAX_[0]:
            ASINH = log(Y + sqrt(Y*Y + 1.0))
        if Y >= XMAX_[0]:
            ASINH = ALN2 + log(Y)
        ASINH = _sign(ASINH, X)
        return ASINH
    ASINH = X
    if Y > SQEPS_[0]:
        ASINH = X*(1.0 + csevl(([2.0*X*X - 1.0], 0), (ASNHCS, 0), (NTERMS_, 0)))
    return ASINH
