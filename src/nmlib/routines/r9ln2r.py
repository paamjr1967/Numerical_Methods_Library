from .._rt import log, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTLN21_ = [0]
NTLN22_ = [0]
XMIN_ = [0.0]
XBIG_ = [0.0]
XMAX_ = [0.0]
LN21CS = [0.1811196251347881, -0.15627123192872464, 0.028676305361557276, -0.005558699655948139, 
    0.001117897665229983, -0.000230805089823279, 4.85988533411e-05, -1.0390127388903e-05, 
    2.248456370739e-06, -4.91405927392e-07, 1.0828256507e-07, -2.4025872763e-08, 5.362460047e-09, 
    -1.202995136e-09, 2.71078892e-10, -6.1323562e-11, 1.3920858e-11, -3.16993e-12, 7.23837e-13, -1.657e-13, 
    3.8018e-14, -8.741e-15, 2.013e-15, -4.64e-16, 1.07e-16, -2.4e-17]
LN22CS = [-0.22242532535020462, -0.06104710010807862, 0.007427235009750394, -0.000933501826163697, 
    0.00012004990768726, -1.570472295282e-05, 2.081874781051e-06, -2.78919557764e-07, 3.7693558237e-08, 
    -5.130902896e-09, 7.02714117e-10, -9.6748595e-11, 1.3381046e-11, -1.858102e-12, 2.58929e-13, 
    -3.6195e-14, 5.074e-15, -7.13e-16, 1e-16, -1.4e-17]

def r9ln2r(_X):
    """Evaluate LOG(1+X) from second order relative accuracy so that LOG(1+X) = X - X**2/2 + X**3*R9LN2R(X)."""
    R9LN2R = 0.0
    X = _X[0][_X[1]]
    EPS = SQEPS = TXMAX = TXBIG = 0.0
    if FIRST_[0]:
        EPS = r1mach(([3], 0))
        NTLN21_[0] = inits((LN21CS, 0), ([26], 0), ([0.1*EPS], 0))
        NTLN22_[0] = inits((LN22CS, 0), ([20], 0), ([0.1*EPS], 0))
        XMIN_[0] = -1.0 + sqrt(r1mach(([4], 0)))
        SQEPS = sqrt(EPS)
        TXMAX = 6.0/SQEPS
        XMAX_[0] = TXMAX - (EPS*(TXMAX*TXMAX) - 2.0*log(TXMAX))/(2.0*EPS*TXMAX)
        TXBIG = 4.0/sqrt(SQEPS)
        XBIG_[0] = TXBIG - (SQEPS*(TXBIG*TXBIG) - 2.0*log(TXBIG))/(2.0*SQEPS*TXBIG)
    FIRST_[0] = False
    if X < -0.625 or X > 0.8125:
        if X < XMIN_[0]:
            xermsg((['SLATEC'], 0), (['R9LN2R'], 0), (['ANSWER LT HALF PRECISION BECAUSE X IS TOO NEAR -1'], 0), ([1], 0), ([1], 0))
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['R9LN2R'], 0), (['NO PRECISION IN ANSWER BECAUSE X IS TOO BIG'], 0), ([3], 0), ([2], 0))
        if X > XBIG_[0]:
            xermsg((['SLATEC'], 0), (['R9LN2R'], 0), (['ANSWER LT HALF PRECISION BECAUSE X IS TOO BIG'], 0), ([2], 0), ([1], 0))
        R9LN2R = (log(1.0 + X) - X*(1.0 - 0.5*X))/X**3
        return R9LN2R
    if X < 0.0:
        R9LN2R = 0.375 + csevl(([16.0*X/5.0 + 1.0], 0), (LN21CS, 0), (NTLN21_, 0))
    if X >= 0.0:
        R9LN2R = 0.375 + csevl(([32.0*X/13.0 - 1.0], 0), (LN22CS, 0), (NTLN22_, 0))
    return R9LN2R
