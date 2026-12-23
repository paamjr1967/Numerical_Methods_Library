from .._rt import log
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach

FIRST_ = [True]
PI26 = 1.644934066848226
NSPENC_ = [0]
XBIG_ = [0.0]
SPENCS = [0.1527365598892406, 0.08169658058051014, 0.00581415714077873, 0.00053716198145415, 5.724704675185e-05, 
    6.67454612164e-06, 8.2764673397e-07, 1.073315673e-07, 1.440077294e-08, 1.98444202e-09, 2.7940058e-10, 
    4.003991e-11, 5.82346e-12, 8.5767e-13, 1.2768e-13, 1.918e-14, 2.9e-15, 4.4e-16, 6e-17]

def spenc(_X):
    """Compute a form of Spence's integral due to K. Mitchell."""
    SPENC = 0.0
    X = _X[0][_X[1]]
    ALN = 0.0
    if FIRST_[0]:
        NSPENC_[0] = inits((SPENCS, 0), ([19], 0), ([0.1*r1mach(([3], 0))], 0))
        XBIG_[0] = 1.0/r1mach(([3], 0))
    FIRST_[0] = False
    if X > 2.0:
        SPENC = 2.0*PI26 - 0.5*log(X)**2
        if X < XBIG_[0]:
            SPENC = SPENC - (1.0 + csevl(([4.0/X - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/X
        return SPENC
    if X > 1.0:
        SPENC = PI26 - 0.5*log(X)*log((X - 1.0)**2/X) + (X - 1.0)*(1.0 + csevl(([4.0*(X - 1.0)/X - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/X
        return SPENC
    if X > 0.5:
        SPENC = PI26
        if X != 1.0:
            SPENC = PI26 - log(X)*log(1.0 - X) - (1.0 - X)*(1.0 + csevl(([4.0*(1.0 - X) - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))
        return SPENC
    if X >= 0.0:
        SPENC = X*(1.0 + csevl(([4.0*X - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))
        return SPENC
    if X > -1.0:
        SPENC = -(0.5*log(1.0 - X)**2) - X*(1.0 + csevl(([4.0*X/(X - 1.0) - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/(X - 1.0)
        return SPENC
    ALN = log(1.0 - X)
    SPENC = -PI26 - 0.5*ALN*(2.0*log(-X) - ALN)
    if X > -XBIG_[0]:
        SPENC = SPENC + (1.0 + csevl(([4.0/(1.0 - X) - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/(1.0 - X)
    return SPENC
