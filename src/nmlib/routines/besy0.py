from .._rt import log, sin, sqrt
from .besj0 import besj0
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
TWODPI = 0.6366197723675814
PI4 = 0.7853981633974483
NTY0_ = [0]
NTM0_ = [0]
NTTH0_ = [0]
XSML_ = [0.0]
XMAX_ = [0.0]
BY0CS = [-0.011277839392865573, -0.12834523756042035, -0.10437884799794249, 0.023662749183969694, 
    -0.002090391647700486, 0.000103975453939057, -3.369747162423e-06, 7.7293842676e-08, -1.324976772e-09, 
    1.7648232e-11, -1.88105e-13, 1.641e-15, -1.1e-17]
BM0CS = [0.09284961637381645, -0.00142987707403484, 2.830579271257e-05, -1.43300611424e-06, 1.2028628046e-07, 
    -1.397113013e-08, 2.04076188e-09, -3.5399669e-10, 7.024759e-11, -1.554107e-11, 3.76226e-12, -9.8282e-13, 
    2.7408e-13, -8.091e-14, 2.511e-14, -8.14e-15, 2.75e-15, -9.6e-16, 3.4e-16, -1.2e-16, 4e-17]
BTH0CS = [-0.24639163774300119, 0.001737098307508963, -6.2183633402968e-05, 4.368050165742e-06, 
    -4.56093019869e-07, 6.2197400101e-08, -1.0300442889e-08, 1.979526776e-09, -4.28198396e-10, 
    1.0203584e-10, -2.6363898e-11, 7.297935e-12, -2.144188e-12, 6.63693e-13, -2.15126e-13, 7.2659e-14, 
    -2.5465e-14, 9.229e-15, -3.448e-15, 1.325e-15, -5.22e-16, 2.1e-16, -8.7e-17, 3.6e-17]

def besy0(_X):
    """Compute the Bessel function of the second kind of order zero."""
    BESY0 = 0.0
    X = _X[0][_X[1]]
    Z = AMPL = THETA = Y = 0.0
    if FIRST_[0]:
        NTY0_[0] = inits((BY0CS, 0), ([13], 0), ([0.1*r1mach(([3], 0))], 0))
        NTM0_[0] = inits((BM0CS, 0), ([21], 0), ([0.1*r1mach(([3], 0))], 0))
        NTTH0_[0] = inits((BTH0CS, 0), ([24], 0), ([0.1*r1mach(([3], 0))], 0))
        XSML_[0] = sqrt(4.0*r1mach(([3], 0)))
        XMAX_[0] = 1.0/r1mach(([4], 0))
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['BESY0'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([1], 0), ([2], 0))
    if X > 4.0:
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['BESY0'], 0), (['NO PRECISION BECAUSE X IS BIG'], 0), ([2], 0), ([2], 0))
        Z = 32.0/(X*X) - 1.0
        AMPL = (0.75 + csevl(([Z], 0), (BM0CS, 0), (NTM0_, 0)))/sqrt(X)
        THETA = X - PI4 + csevl(([Z], 0), (BTH0CS, 0), (NTTH0_, 0))/X
        BESY0 = AMPL*sin(THETA)
        return BESY0
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    BESY0 = TWODPI*log(0.5*X)*besj0(_X) + 0.375 + csevl(([0.125*Y - 1.0], 0), (BY0CS, 0), (NTY0_, 0))
    return BESY0
