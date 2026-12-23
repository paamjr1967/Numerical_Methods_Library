from .._rt import exp, log, sqrt
from .besi0 import besi0
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTK0_ = [0]
NTAK0_ = [0]
NTAK02_ = [0]
XSML_ = [0.0]
BK0CS = [-0.03532739323390277, 0.3442898999246285, 0.0359799365153615, 0.001264615411446926, 
    2.286212103119451e-05, 2.5347910790261e-07, 1.90451637722e-09, 1.034969525e-11, 4.259816e-14, 
    1.3744e-16, 3.5e-19]
AK0CS = [-0.07643947903327941, -0.02235652605699819, 0.00077341811546938, -4.281006688886e-05, 3.08170017386e-06, 
    -2.639367222e-07, 2.563713036e-08, -2.74270554e-09, 3.1694296e-10, -3.902353e-11, 5.06804e-12, 
    -6.8895e-13, 9.744e-14, -1.427e-14, 2.15e-15, -3.3e-16, 5e-17]
AK02CS = [-0.01201869826307592, -0.00917485269102569, 0.0001444550931775, -4.01361417543e-06, 1.5678318108e-07, 
    -7.77011043e-09, 4.6111825e-10, -3.158592e-11, 2.43501e-12, -2.0743e-13, 1.925e-14, -1.92e-15, 2e-16, 
    -2e-17]

def besk0e(_X):
    """Compute the exponentially scaled modified (hyperbolic) Bessel function of the third kind of order zero."""
    BESK0E = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTK0_[0] = inits((BK0CS, 0), ([11], 0), ([0.1*r1mach(([3], 0))], 0))
        NTAK0_[0] = inits((AK0CS, 0), ([17], 0), ([0.1*r1mach(([3], 0))], 0))
        NTAK02_[0] = inits((AK02CS, 0), ([14], 0), ([0.1*r1mach(([3], 0))], 0))
        XSML_[0] = sqrt(4.0*r1mach(([3], 0)))
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['BESK0E'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([2], 0), ([2], 0))
    if X > 2.0:
        if X <= 8.0:
            BESK0E = (1.25 + csevl(([(16.0/X - 5.0)/3.0], 0), (AK0CS, 0), (NTAK0_, 0)))/sqrt(X)
        if X > 8.0:
            BESK0E = (1.25 + csevl(([16.0/X - 1.0], 0), (AK02CS, 0), (NTAK02_, 0)))/sqrt(X)
        return BESK0E
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    BESK0E = exp(X)*(-(log(0.5*X)*besi0(_X)) - 0.25 + csevl(([0.5*Y - 1.0], 0), (BK0CS, 0), (NTK0_, 0)))
    return BESK0E
