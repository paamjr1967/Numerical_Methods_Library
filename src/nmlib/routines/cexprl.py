from .._rt import cexp, log
from .r1mach import r1mach

FIRST_ = [True]
NTERMS_ = [0]
RBND_ = [0.0]

def cexprl(_Z):
    """Calculate the relative error exponential (EXP(X)-1)/X."""
    CEXPRL = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    ALNEPS = XN = XLN = R = 0.0
    I = 0
    if FIRST_[0]:
        ALNEPS = log(r1mach(([3], 0)))
        XN = 3.72 - 0.3*ALNEPS
        XLN = log((XN + 1.0)/1.36)
        NTERMS_[0] = int(XN - (XN*XLN + ALNEPS)/(XLN + 1.36) + 1.5)
        RBND_[0] = r1mach(([3], 0))
    FIRST_[0] = False
    R = abs(Z)
    if R > 0.5:
        CEXPRL = (cexp(Z) - 1.0)/Z
    if R > 0.5:
        return CEXPRL
    CEXPRL = complex(1.0, 0.0)
    if R < RBND_[0]:
        return CEXPRL
    CEXPRL = complex(0.0, 0.0)
    for I in range(1, NTERMS_[0] + 1):
        CEXPRL = 1.0 + CEXPRL*Z/(NTERMS_[0] + 2 - I)
    return CEXPRL
