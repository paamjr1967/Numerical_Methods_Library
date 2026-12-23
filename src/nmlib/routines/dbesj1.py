from .._rt import _sign, cos, sqrt
from .d1mach import d1mach
from .d9b1mp import d9b1mp
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

XSML_ = [0.0]
XMIN_ = [0.0]
FIRST_ = [True]
NTJ1_ = [0]
BJ1CS = [-0.11726141513332787, -0.2536152183079064, 0.050127080984469566, -0.004631514809625082, 
    0.000247996229415914, -8.678948686278825e-06, 2.1429391714379368e-07, -3.93609307918318e-09, 
    5.59118231794688e-11, -6.327616404661393e-13, 5.840991610857247e-15, -4.4825338187012584e-17, 
    2.9053844926250247e-19, -1.6117321978414417e-21, 7.739478819392746e-24, -3.2486937821119987e-26, 
    1.2022376772274103e-28, -3.952012212651349e-31, 1.1616780822664534e-33]

def dbesj1(_X):
    """Compute the Bessel function of the first kind of order one."""
    DBESJ1 = 0.0
    X = _X[0][_X[1]]
    AMPL_ = [0.0]
    THETA_ = [0.0]
    Y = 0.0
    if FIRST_[0]:
        NTJ1_[0] = initds((BJ1CS, 0), ([19], 0), ([0.1*d1mach(([3], 0))], 0))
        XSML_[0] = sqrt(8.0*d1mach(([3], 0)))
        XMIN_[0] = 2.0*d1mach(([1], 0))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 4.0:
        d9b1mp(([Y], 0), (AMPL_, 0), (THETA_, 0))
        DBESJ1 = _sign(AMPL_[0], X)*cos(THETA_[0])
        return DBESJ1
    DBESJ1 = 0.0
    if Y == 0.0:
        return DBESJ1
    if Y <= XMIN_[0]:
        xermsg((['SLATEC'], 0), (['DBESJ1'], 0), (['ABS(X) SO SMALL J1 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
    if Y > XMIN_[0]:
        DBESJ1 = 0.5*X
    if Y > XSML_[0]:
        DBESJ1 = X*(0.25 + dcsevl(([0.125*Y*Y - 1.0], 0), (BJ1CS, 0), (NTJ1_, 0)))
    return DBESJ1
