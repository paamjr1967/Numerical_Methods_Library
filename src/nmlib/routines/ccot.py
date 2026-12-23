from .._rt import cos, cosh, sin, sinh, sqrt
from .r1mach import r1mach
from .xerclr import xerclr
from .xermsg import xermsg

SQEPS_ = [0.0]

def ccot(_Z):
    """Compute the cotangent."""
    CCOT = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    X2 = Y2 = SN2X = DEN = 0.0
    if SQEPS_[0] == 0.0:
        SQEPS_[0] = sqrt(r1mach(([4], 0)))
    X2 = 2.0*Z.real
    Y2 = 2.0*Z.imag
    SN2X = sin(X2)
    xerclr()
    DEN = cosh(Y2) - cos(X2)
    if DEN == 0.0:
        xermsg((['SLATEC'], 0), (['CCOT'], 0), (['COT IS SINGULAR FOR INPUT Z (X IS 0 OR PI AND Y IS 0)'], 0), ([2], 0), ([2], 0))
    if abs(DEN) > max(abs(X2), 1.0)*SQEPS_[0]:
        CCOT = complex(SN2X/DEN, -(sinh(Y2)/DEN))
        return CCOT
    xerclr()
    xermsg((['SLATEC'], 0), (['CCOT'], 0), (['ANSWER LT HALF PRECISION, ABS(X) TOO BIG OR X TOO NEAR ' + '0 OR PI'], 0), ([1], 0), ([1], 0))
    CCOT = complex(SN2X/DEN, -(sinh(Y2)/DEN))
    return CCOT
