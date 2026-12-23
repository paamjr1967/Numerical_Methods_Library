from .._rt import exp, log, sin, sqrt
from .besj1 import besj1
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
TWODPI = 0.6366197723675814
PI4 = 0.7853981633974483
NTY1_ = [0]
NTM1_ = [0]
NTTH1_ = [0]
XMIN_ = [0.0]
XSML_ = [0.0]
XMAX_ = [0.0]
BY1CS = [0.032080471006119084, 1.2627078974335004, 0.006499961899923175, -0.08936164528860505, 
    0.013250881221757096, -0.0008979059119648352, 3.647361487958306e-05, -1.001374381666e-06, 
    1.99453965739e-08, -3.0230656018e-10, 3.60987815e-12, -3.487488e-14, 2.7838e-16, -1.86e-18]
BM1CS = [0.1047362510931285, 0.00442443893702345, -5.661639504035e-05, 2.31349417339e-06, -1.7377182007e-07, 
    1.89320993e-08, -2.65416023e-09, 4.4740209e-10, -8.691795e-11, 1.891492e-11, -4.51884e-12, 1.16765e-12, 
    -3.2265e-13, 9.45e-14, -2.913e-14, 9.39e-15, -3.15e-15, 1.09e-15, -3.9e-16, 1.4e-16, -5e-17]
BTH1CS = [0.7406014102631385, -0.00457175565963769, 0.000119818510964326, -6.964561891648e-06, 6.55495621447e-07, 
    -8.4066228945e-08, 1.3376886564e-08, -2.499565654e-09, 5.294951e-10, -1.24135944e-10, 3.1656485e-11, 
    -8.66864e-12, 2.523758e-12, -7.75085e-13, 2.49527e-13, -8.3773e-14, 2.9205e-14, -1.0534e-14, 3.919e-15, 
    -1.5e-15, 5.89e-16, -2.37e-16, 9.7e-17, -4e-17]

def besy1(_X):
    """Compute the Bessel function of the second kind of order one."""
    BESY1 = 0.0
    X = _X[0][_X[1]]
    Z = AMPL = THETA = Y = 0.0
    if FIRST_[0]:
        NTY1_[0] = inits((BY1CS, 0), ([14], 0), ([0.1*r1mach(([3], 0))], 0))
        NTM1_[0] = inits((BM1CS, 0), ([21], 0), ([0.1*r1mach(([3], 0))], 0))
        NTTH1_[0] = inits((BTH1CS, 0), ([24], 0), ([0.1*r1mach(([3], 0))], 0))
        XMIN_[0] = 1.571*exp(max(log(r1mach(([1], 0))), -log(r1mach(([2], 0)))) + 0.01)
        XSML_[0] = sqrt(4.0*r1mach(([3], 0)))
        XMAX_[0] = 1.0/r1mach(([4], 0))
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['BESY1'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([1], 0), ([2], 0))
    if X > 4.0:
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['BESY1'], 0), (['NO PRECISION BECAUSE X IS BIG'], 0), ([2], 0), ([2], 0))
        Z = 32.0/(X*X) - 1.0
        AMPL = (0.75 + csevl(([Z], 0), (BM1CS, 0), (NTM1_, 0)))/sqrt(X)
        THETA = X - 3.0*PI4 + csevl(([Z], 0), (BTH1CS, 0), (NTTH1_, 0))/X
        BESY1 = AMPL*sin(THETA)
        return BESY1
    if X < XMIN_[0]:
        xermsg((['SLATEC'], 0), (['BESY1'], 0), (['X SO SMALL Y1 OVERFLOWS'], 0), ([3], 0), ([2], 0))
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    BESY1 = TWODPI*log(0.5*X)*besj1(_X) + (0.5 + csevl(([0.125*Y - 1.0], 0), (BY1CS, 0), (NTY1_, 0)))/X
    return BESY1
