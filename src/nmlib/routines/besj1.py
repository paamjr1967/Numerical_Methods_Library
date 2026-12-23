from .._rt import _sign, cos, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
PI4 = 0.7853981633974483
NTJ1_ = [0]
NTM1_ = [0]
NTTH1_ = [0]
XSML_ = [0.0]
XMIN_ = [0.0]
XMAX_ = [0.0]
BJ1CS = [-0.11726141513332787, -0.2536152183079064, 0.050127080984469566, -0.004631514809625081, 
    0.000247996229415914, -8.678948686278e-06, 2.14293917143e-07, -3.936093079e-09, 5.5911823e-11, 
    -6.32761e-13, 5.84e-15, -4.4e-17]
BM1CS = [0.1047362510931285, 0.00442443893702345, -5.661639504035e-05, 2.31349417339e-06, -1.7377182007e-07, 
    1.89320993e-08, -2.65416023e-09, 4.4740209e-10, -8.691795e-11, 1.891492e-11, -4.51884e-12, 1.16765e-12, 
    -3.2265e-13, 9.45e-14, -2.913e-14, 9.39e-15, -3.15e-15, 1.09e-15, -3.9e-16, 1.4e-16, -5e-17]
BTH1CS = [0.7406014102631385, -0.00457175565963769, 0.000119818510964326, -6.964561891648e-06, 6.55495621447e-07, 
    -8.4066228945e-08, 1.3376886564e-08, -2.499565654e-09, 5.294951e-10, -1.24135944e-10, 3.1656485e-11, 
    -8.66864e-12, 2.523758e-12, -7.75085e-13, 2.49527e-13, -8.3773e-14, 2.9205e-14, -1.0534e-14, 3.919e-15, 
    -1.5e-15, 5.89e-16, -2.37e-16, 9.7e-17, -4e-17]

def besj1(_X):
    """Compute the Bessel function of the first kind of order one."""
    BESJ1 = 0.0
    X = _X[0][_X[1]]
    Y = Z = AMPL = THETA = 0.0
    if FIRST_[0]:
        NTJ1_[0] = inits((BJ1CS, 0), ([12], 0), ([0.1*r1mach(([3], 0))], 0))
        NTM1_[0] = inits((BM1CS, 0), ([21], 0), ([0.1*r1mach(([3], 0))], 0))
        NTTH1_[0] = inits((BTH1CS, 0), ([24], 0), ([0.1*r1mach(([3], 0))], 0))
        XSML_[0] = sqrt(8.0*r1mach(([3], 0)))
        XMIN_[0] = 2.0*r1mach(([1], 0))
        XMAX_[0] = 1.0/r1mach(([4], 0))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 4.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['BESJ1'], 0), (['NO PRECISION BECAUSE ABS(X) IS TOO BIG'], 0), ([2], 0), ([2], 0))
        Z = 32.0/(Y*Y) - 1.0
        AMPL = (0.75 + csevl(([Z], 0), (BM1CS, 0), (NTM1_, 0)))/sqrt(Y)
        THETA = Y - 3.0*PI4 + csevl(([Z], 0), (BTH1CS, 0), (NTTH1_, 0))/Y
        BESJ1 = _sign(AMPL, X)*cos(THETA)
        return BESJ1
    BESJ1 = 0.0
    if Y == 0.0:
        return BESJ1
    if Y <= XMIN_[0]:
        xermsg((['SLATEC'], 0), (['BESJ1'], 0), (['ABS(X) SO SMALL J1 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
    if Y > XMIN_[0]:
        BESJ1 = 0.5*X
    if Y > XSML_[0]:
        BESJ1 = X*(0.25 + csevl(([0.125*Y*Y - 1.0], 0), (BJ1CS, 0), (NTJ1_, 0)))
    return BESJ1
