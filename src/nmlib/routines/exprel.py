from .._rt import exp, log
from .r1mach import r1mach

FIRST_ = [True]
NTERMS_ = [0]
XBND_ = [0.0]

def exprel(_X):
    """Calculate the relative error exponential (EXP(X)-1)/X."""
    EXPREL = 0.0
    X = _X[0][_X[1]]
    ALNEPS = XN = XLN = ABSX = 0.0
    I = 0
    if FIRST_[0]:
        ALNEPS = log(r1mach(([3], 0)))
        XN = 3.72 - 0.3*ALNEPS
        XLN = log((XN + 1.0)/1.36)
        NTERMS_[0] = int(XN - (XN*XLN + ALNEPS)/(XLN + 1.36) + 1.5)
        XBND_[0] = r1mach(([3], 0))
    FIRST_[0] = False
    ABSX = abs(X)
    if ABSX > 0.5:
        EXPREL = (exp(X) - 1.0)/X
    if ABSX > 0.5:
        return EXPREL
    EXPREL = 1.0
    if ABSX < XBND_[0]:
        return EXPREL
    EXPREL = 0.0
    for I in range(1, NTERMS_[0] + 1):
        EXPREL = 1.0 + EXPREL*X/(NTERMS_[0] + 2 - I)
    return EXPREL
