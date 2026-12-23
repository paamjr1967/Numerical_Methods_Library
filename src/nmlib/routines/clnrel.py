from .._rt import clog, sqrt
from .alnrel import alnrel
from .carg import carg
from .r1mach import r1mach
from .xermsg import xermsg

SQEPS_ = [0.0]

def clnrel(_Z):
    """Evaluate ln(1+X) accurate in the sense of relative error."""
    CLNREL = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    RHO = X = 0.0
    if SQEPS_[0] == 0.0:
        SQEPS_[0] = sqrt(r1mach(([4], 0)))
    if abs(1.0 + Z) < SQEPS_[0]:
        xermsg((['SLATEC'], 0), (['CLNREL'], 0), (['ANSWER LT HALF PRECISION BECAUSE Z TOO NEAR -1'], 0), ([1], 0), ([1], 0))
    RHO = abs(Z)
    if RHO > 0.375:
        CLNREL = clog(1.0 + Z)
    if RHO > 0.375:
        return CLNREL
    X = Z.real
    CLNREL = complex(0.5*alnrel(([2.0*X + RHO*RHO], 0)), carg(([1.0 + Z], 0)))
    return CLNREL
