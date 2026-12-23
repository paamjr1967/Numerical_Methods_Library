from .._rt import cos, sin
from .carg import carg
from .cbrt import cbrt

def ccbrt(_Z):
    """Compute the cube root."""
    CCBRT = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    THETA = R = 0.0
    THETA = carg(_Z)/3.0
    R = cbrt(([abs(Z)], 0))
    CCBRT = complex(R*cos(THETA), R*sin(THETA))
    return CCBRT
