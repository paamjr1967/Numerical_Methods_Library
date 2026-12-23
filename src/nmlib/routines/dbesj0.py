from .._rt import cos, sqrt
from .d1mach import d1mach
from .d9b0mp import d9b0mp
from .dcsevl import dcsevl
from .initds import initds

XSML_ = [0.0]
FIRST_ = [True]
NTJ0_ = [0]
BJ0CS = [0.10025416196893913, -0.6652230077644051, 0.2489837034982813, -0.03325272317003577, 
    0.0023114179304694017, -9.911277419950809e-05, 2.891670864399881e-06, -6.121085866303263e-08, 
    9.838650793856784e-10, -1.2423551597301765e-11, 1.2654336302559046e-13, -1.0619456495287245e-15, 
    7.470621075802456e-18, -4.469703227441278e-20, 2.302428158433744e-22, -1.0319144794166698e-24, 
    4.060817827487332e-27, -1.4143836005240915e-29, 4.391090549669888e-32]

def dbesj0(_X):
    """Compute the Bessel function of the first kind of order zero."""
    DBESJ0 = 0.0
    X = _X[0][_X[1]]
    AMPL_ = [0.0]
    THETA_ = [0.0]
    Y = 0.0
    if FIRST_[0]:
        NTJ0_[0] = initds((BJ0CS, 0), ([19], 0), ([0.1*d1mach(([3], 0))], 0))
        XSML_[0] = sqrt(8.0*d1mach(([3], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 4.0:
        d9b0mp(([Y], 0), (AMPL_, 0), (THETA_, 0))
        DBESJ0 = AMPL_[0]*cos(THETA_[0])
        return DBESJ0
    DBESJ0 = 1.0
    if Y > XSML_[0]:
        DBESJ0 = dcsevl(([0.125*Y*Y - 1.0], 0), (BJ0CS, 0), (NTJ0_, 0))
    return DBESJ0
