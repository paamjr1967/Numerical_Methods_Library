from .._rt import _sign, log, sqrt
from .d1mach import d1mach
from .dcsevl import dcsevl
from .derfc import derfc
from .initds import initds

SQEPS_ = [0.0]
SQRTPI = 1.772453850905516
XBIG_ = [0.0]
FIRST_ = [True]
NTERF_ = [0]
ERFCS = [-0.049046121234691806, -0.14226120510371365, 0.010035582187599796, -0.0005768764699767485, 
    2.741993125219606e-05, -1.1043175507344507e-06, 3.8488755420345036e-08, -1.1808582533875466e-09, 
    3.2334215826050907e-11, -7.991015947004549e-13, 1.7990725113961456e-14, -3.718635487818693e-16, 
    7.103599003714253e-18, -1.2612455119155226e-19, 2.0916406941769294e-21, -3.2539731029314073e-23, 
    4.766867209797675e-25, -6.598012078285134e-27, 8.655011469963763e-29, -1.0788925177498064e-30, 
    1.2811883993017003e-32]

def derf(_X):
    """Compute the error function."""
    DERF = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTERF_[0] = initds((ERFCS, 0), ([21], 0), ([0.1*d1mach(([3], 0))], 0))
        XBIG_[0] = sqrt(-log(SQRTPI*d1mach(([3], 0))))
        SQEPS_[0] = sqrt(2.0*d1mach(([3], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 1.0:
        if Y <= XBIG_[0]:
            DERF = _sign(1.0 - derfc(([Y], 0)), X)
        if Y > XBIG_[0]:
            DERF = _sign(1.0, X)
        return DERF
    if Y <= SQEPS_[0]:
        DERF = 2.0*X*X/SQRTPI
    if Y > SQEPS_[0]:
        DERF = X*(1.0 + dcsevl(([2.0*X*X - 1.0], 0), (ERFCS, 0), (NTERF_, 0)))
    return DERF
