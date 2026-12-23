from .._rt import log
from .d1mach import d1mach
from .dcsevl import dcsevl
from .initds import initds

PI26 = 1.6449340668482264
XBIG_ = [0.0]
FIRST_ = [True]
NSPENC_ = [0]
SPENCS = [0.1527365598892406, 0.08169658058051014, 0.005814157140778731, 0.0005371619814541527, 
    5.724704675185826e-05, 6.6745461216493364e-06, 8.276467339715677e-07, 1.073315673030679e-07, 
    1.4400772943032394e-08, 1.9844420299659065e-09, 2.7940058221636385e-10, 4.0039913108833116e-11, 
    5.8234628920446385e-12, 8.576708692638689e-13, 1.276862586280193e-13, 1.918826209042517e-14, 
    2.907319206977138e-15, 4.4371126852767803e-16, 6.8157277874146e-17, 1.0530173860155745e-17, 
    1.635389806752377e-18, 2.551852874940464e-19, 3.99902062199936e-20, 6.291501645216812e-21, 
    9.933827435675679e-22, 1.5736795707499649e-22, 2.500595316849476e-23, 3.984740918383811e-24, 
    6.366473210082844e-25, 1.0196742872396784e-25, 1.636881058913519e-26, 2.6333104394176502e-27, 
    4.244811560123977e-28, 6.855411983680052e-29, 1.1091224334380564e-29, 1.7974313049998914e-30, 
    2.917505845976095e-31, 4.742646808928671e-32]

def dspenc(_X):
    """Compute a form of Spence's integral due to K. Mitchell."""
    DSPENC = 0.0
    X = _X[0][_X[1]]
    ALN = 0.0
    if FIRST_[0]:
        NSPENC_[0] = initds((SPENCS, 0), ([38], 0), ([0.1*d1mach(([3], 0))], 0))
        XBIG_[0] = 1.0/d1mach(([3], 0))
    FIRST_[0] = False
    if X > 2.0:
        DSPENC = 2.0*PI26 - 0.5*log(X)**2
        if X < XBIG_[0]:
            DSPENC = DSPENC - (1.0 + dcsevl(([4.0/X - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/X
        return DSPENC
    if X > 1.0:
        DSPENC = PI26 - 0.5*log(X)*log((X - 1.0)**2/X) + (X - 1.0)*(1.0 + dcsevl(([4.0*(X - 1.0)/X - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/X
        return DSPENC
    if X > 0.5:
        DSPENC = PI26
        if X != 1.0:
            DSPENC = PI26 - log(X)*log(1.0 - X) - (1.0 - X)*(1.0 + dcsevl(([4.0*(1.0 - X) - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))
        return DSPENC
    if X >= 0.0:
        DSPENC = X*(1.0 + dcsevl(([4.0*X - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))
        return DSPENC
    if X > -1.0:
        DSPENC = -(0.5*log(1.0 - X)**2) - X*(1.0 + dcsevl(([4.0*X/(X - 1.0) - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/(X - 1.0)
        return DSPENC
    ALN = log(1.0 - X)
    DSPENC = -PI26 - 0.5*ALN*(2.0*log(-X) - ALN)
    if X > -XBIG_[0]:
        DSPENC = DSPENC + (1.0 + dcsevl(([4.0/(1.0 - X) - 1.0], 0), (SPENCS, 0), (NSPENC_, 0)))/(1.0 - X)
    return DSPENC
