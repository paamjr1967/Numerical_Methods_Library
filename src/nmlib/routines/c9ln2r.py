from .._rt import clog
from .r9atn1 import r9atn1
from .r9ln2r import r9ln2r

def c9ln2r(_Z):
    """Evaluate LOG(1+Z) from second order relative accuracy so that  LOG(1+Z) = Z - Z**2/2 + Z**3*C9LN2R(Z)."""
    C9LN2R = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    X = Y = CABSZ = XZ = YZ = ARG = RPART = Y1X = AIPART = 0.0
    X = Z.real
    Y = Z.imag
    CABSZ = abs(Z)
    if CABSZ > 0.8125:
        C9LN2R = (clog(1.0 + Z) - Z*(1.0 - 0.5*Z))/Z**3
        return C9LN2R
    C9LN2R = complex(1.0/3.0, 0.0)
    if CABSZ == 0.0:
        return C9LN2R
    XZ = X/CABSZ
    YZ = Y/CABSZ
    ARG = 2.0*XZ + CABSZ
    RPART = 0.5*ARG**3*r9ln2r(([CABSZ*ARG], 0)) - XZ - 0.25*CABSZ
    Y1X = YZ/(1.0 + X)
    AIPART = Y1X*(XZ*XZ + Y1X*Y1X*r9atn1(([CABSZ*Y1X], 0)))
    C9LN2R = complex(XZ, -YZ)**3*complex(RPART, AIPART)
    return C9LN2R
