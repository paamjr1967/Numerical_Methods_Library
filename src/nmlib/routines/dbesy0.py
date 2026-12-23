from .._rt import log, sin, sqrt
from .d1mach import d1mach
from .d9b0mp import d9b0mp
from .dbesj0 import dbesj0
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

TWODPI = 0.6366197723675814
XSML_ = [0.0]
FIRST_ = [True]
NTY0_ = [0]
BY0CS = [-0.011277839392865573, -0.12834523756042035, -0.10437884799794249, 0.023662749183969694, 
    -0.002090391647700486, 0.00010397545393905725, -3.369747162423972e-06, 7.729384267670667e-08, 
    -1.3249767726642596e-09, 1.764823261540453e-11, -1.8810550715801962e-13, 1.6418654853661494e-15, 
    -1.1956594386046061e-17, 7.377296297440186e-20, -3.9068434767104375e-22, 1.795503664436158e-24, 
    -7.22962712544801e-27, 2.5717279316351685e-29, -8.141268814163695e-32]

def dbesy0(_X):
    """Compute the Bessel function of the second kind of order zero."""
    DBESY0 = 0.0
    X = _X[0][_X[1]]
    AMPL_ = [0.0]
    THETA_ = [0.0]
    Y = 0.0
    if FIRST_[0]:
        NTY0_[0] = initds((BY0CS, 0), ([19], 0), ([0.1*d1mach(([3], 0))], 0))
        XSML_[0] = sqrt(4.0*d1mach(([3], 0)))
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['DBESY0'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([1], 0), ([2], 0))
    if X > 4.0:
        d9b0mp(_X, (AMPL_, 0), (THETA_, 0))
        DBESY0 = AMPL_[0]*sin(THETA_[0])
        return DBESY0
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    DBESY0 = TWODPI*log(0.5*X)*dbesj0(_X) + 0.375 + dcsevl(([0.125*Y - 1.0], 0), (BY0CS, 0), (NTY0_, 0))
    return DBESY0
