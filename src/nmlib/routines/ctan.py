from .._rt import cos, cosh, sin, sinh, sqrt
from .r1mach import r1mach
from .xerclr import xerclr
from .xermsg import xermsg

SQEPS_ = [0.0]

def ctan(_Z):
    """Compute the complex tangent."""
    CTAN = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    X2 = Y2 = SN2X = DEN = 0.0
    if SQEPS_[0] == 0.0:
        SQEPS_[0] = sqrt(r1mach(([4], 0)))
    X2 = 2.0*Z.real
    Y2 = 2.0*Z.imag
    SN2X = sin(X2)
    xerclr()
    DEN = cos(X2) + cosh(Y2)
    if DEN == 0.0:
        xermsg((['SLATEC'], 0), (['CTAN'], 0), (['TAN IS SINGULAR FOR INPUT Z (X IS PI/2 OR 3*PI/2 AND Y IS 0)'], 0), ([2], 0), ([2], 0))
    if abs(DEN) > max(abs(X2), 1.0)*SQEPS_[0]:
        CTAN = complex(SN2X/DEN, sinh(Y2)/DEN)
        return CTAN
    xerclr()
    xermsg((['SLATEC'], 0), (['CTAN'], 0), (['ANSWER LT HALF PRECISION, ABS(X) TOO BIG OR X TOO NEAR ' + 'PI/2 OR 3*PI/2'], 0), ([1], 0), ([1], 0))
    CTAN = complex(SN2X/DEN, sinh(Y2)/DEN)
    return CTAN
