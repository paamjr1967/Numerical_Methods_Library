from .._rt import exp, log
from .d1mach import d1mach

XBND_ = [0.0]
FIRST_ = [True]
NTERMS_ = [0]

def dexprl(_X):
    """Calculate the relative error exponential (EXP(X)-1)/X."""
    DEXPRL = 0.0
    X = _X[0][_X[1]]
    ABSX = ALNEPS = XLN = XN = 0.0
    I = 0
    if FIRST_[0]:
        ALNEPS = log(d1mach(([3], 0)))
        XN = 3.72 - 0.3*ALNEPS
        XLN = log((XN + 1.0)/1.36)
        NTERMS_[0] = int(XN - (XN*XLN + ALNEPS)/(XLN + 1.36) + 1.5)
        XBND_[0] = d1mach(([3], 0))
    FIRST_[0] = False
    ABSX = abs(X)
    if ABSX > 0.5:
        DEXPRL = (exp(X) - 1.0)/X
    if ABSX > 0.5:
        return DEXPRL
    DEXPRL = 1.0
    if ABSX < XBND_[0]:
        return DEXPRL
    DEXPRL = 0.0
    for I in range(1, NTERMS_[0] + 1):
        DEXPRL = 1.0 + DEXPRL*X/(NTERMS_[0] + 2 - I)
    return DEXPRL
