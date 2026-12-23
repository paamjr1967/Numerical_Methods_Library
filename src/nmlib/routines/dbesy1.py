from .._rt import exp, log, sin, sqrt
from .d1mach import d1mach
from .d9b1mp import d9b1mp
from .dbesj1 import dbesj1
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

TWODPI = 0.6366197723675814
XMIN_ = [0.0]
XSML_ = [0.0]
FIRST_ = [True]
NTY1_ = [0]
BY1CS = [0.032080471006119084, 1.2627078974335004, 0.006499961899923175, -0.08936164528860505, 
    0.013250881221757096, -0.0008979059119648352, 3.647361487958307e-05, -1.0013743816660006e-06, 
    1.994539657390174e-08, -3.023065601803382e-10, 3.609878156947812e-12, -3.4874882972875824e-14, 
    2.7838789715591767e-16, -1.8678709686194878e-18, 1.0685315339116827e-20, -5.274721956684482e-23, 
    2.2701994031556643e-25, -8.595390353945232e-28, 2.8854043798337947e-30, -8.647541138937173e-33]

def dbesy1(_X):
    """Compute the Bessel function of the second kind of order one."""
    DBESY1 = 0.0
    X = _X[0][_X[1]]
    AMPL_ = [0.0]
    THETA_ = [0.0]
    Y = 0.0
    if FIRST_[0]:
        NTY1_[0] = initds((BY1CS, 0), ([20], 0), ([0.1*d1mach(([3], 0))], 0))
        XMIN_[0] = 1.571*exp(max(log(d1mach(([1], 0))), -log(d1mach(([2], 0)))) + 0.01)
        XSML_[0] = sqrt(4.0*d1mach(([3], 0)))
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['DBESY1'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([1], 0), ([2], 0))
    if X > 4.0:
        d9b1mp(_X, (AMPL_, 0), (THETA_, 0))
        DBESY1 = AMPL_[0]*sin(THETA_[0])
        return DBESY1
    if X < XMIN_[0]:
        xermsg((['SLATEC'], 0), (['DBESY1'], 0), (['X SO SMALL Y1 OVERFLOWS'], 0), ([3], 0), ([2], 0))
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    DBESY1 = TWODPI*log(0.5*X)*dbesj1(_X) + (0.5 + dcsevl(([0.125*Y - 1.0], 0), (BY1CS, 0), (NTY1_, 0)))/X
    return DBESY1
