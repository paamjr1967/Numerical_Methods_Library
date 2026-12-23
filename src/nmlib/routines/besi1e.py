from .._rt import _sign, exp, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTI1_ = [0]
NTAI1_ = [0]
NTAI12_ = [0]
XMIN_ = [0.0]
XSML_ = [0.0]
BI1CS = [-0.001971713261099859, 0.4073488766754648, 0.03483899429995946, 0.001545394556300123, 
    4.1888521098377e-05, 7.64902676483e-07, 1.0042493924e-08, 9.9322077e-11, 7.6638e-13, 4.741e-15, 2.4e-17]
AI1CS = [-0.02846744181881479, -0.01922953231443221, -0.00061151858579437, -2.06997125335e-05, 8.58561914581e-06, 
    1.04949824671e-06, -2.9183389184e-07, -1.559378146e-08, 1.318012367e-08, -1.44842341e-09, 
    -2.9085122e-10, 1.2663889e-10, -1.664947e-11, -1.66665e-12, 1.2426e-12, -2.7315e-13, 2.023e-14, 7.3e-15, 
    -3.33e-15, 7.1e-16, -6e-17]
AI12CS = [0.02857623501828014, -0.00976109749136147, -0.00011058893876263, -3.88256480887e-06, -2.5122362377e-07, 
    -2.631468847e-08, -3.83538039e-09, -5.5897433e-10, -1.897495e-11, 3.252602e-11, 1.41258e-11, 
    2.03564e-12, -7.1985e-13, -4.0836e-13, -2.101e-14, 4.273e-14, 1.041e-14, -3.82e-15, -1.86e-15, 3.3e-16, 
    2.8e-16, -3e-17]

def besi1e(_X):
    """Compute the exponentially scaled modified (hyperbolic) Bessel function of the first kind of order one."""
    BESI1E = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTI1_[0] = inits((BI1CS, 0), ([11], 0), ([0.1*r1mach(([3], 0))], 0))
        NTAI1_[0] = inits((AI1CS, 0), ([21], 0), ([0.1*r1mach(([3], 0))], 0))
        NTAI12_[0] = inits((AI12CS, 0), ([22], 0), ([0.1*r1mach(([3], 0))], 0))
        XMIN_[0] = 2.0*r1mach(([1], 0))
        XSML_[0] = sqrt(4.5*r1mach(([3], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 3.0:
        if Y <= 8.0:
            BESI1E = (0.375 + csevl(([(48.0/Y - 11.0)/5.0], 0), (AI1CS, 0), (NTAI1_, 0)))/sqrt(Y)
        if Y > 8.0:
            BESI1E = (0.375 + csevl(([16.0/Y - 1.0], 0), (AI12CS, 0), (NTAI12_, 0)))/sqrt(Y)
        BESI1E = _sign(BESI1E, X)
        return BESI1E
    BESI1E = 0.0
    if Y == 0.0:
        return BESI1E
    if Y <= XMIN_[0]:
        xermsg((['SLATEC'], 0), (['BESI1E'], 0), (['ABS(X) SO SMALL I1 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
    if Y > XMIN_[0]:
        BESI1E = 0.5*X
    if Y > XSML_[0]:
        BESI1E = X*(0.875 + csevl(([Y*Y/4.5 - 1.0], 0), (BI1CS, 0), (NTI1_, 0)))
    BESI1E = exp(-Y)*BESI1E
    return BESI1E
