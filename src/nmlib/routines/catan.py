from .._rt import atan2, log, sqrt
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
PI2 = 1.5707963267948966
NTERMS_ = [0]
SQEPS_ = [0.0]
RMIN_ = [0.0]
RMAX_ = [0.0]

def catan(_Z):
    """Compute the complex arc tangent."""
    CATAN = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    Z2 = complex(0.0, 0.0)
    R = TWOI = X = Y = R2 = XANS = YANS = 0.0
    I = 0
    if FIRST_[0]:
        NTERMS_[0] = int(-(0.4343*log(r1mach(([3], 0)))) + 1.0)
        SQEPS_[0] = sqrt(r1mach(([4], 0)))
        RMIN_[0] = sqrt(3.0*r1mach(([3], 0)))
        RMAX_[0] = 1.0/r1mach(([3], 0))
    FIRST_[0] = False
    R = abs(Z)
    if not R > 0.1:
        CATAN = Z
        if R < RMIN_[0]:
            return CATAN
        CATAN = complex(0.0, 0.0)
        Z2 = Z*Z
        for I in range(1, NTERMS_[0] + 1):
            TWOI = float(2*(NTERMS_[0] - I) + 1)
            CATAN = 1.0/TWOI - Z2*CATAN
        CATAN = Z*CATAN
        return CATAN
    if R > RMAX_[0]:
        CATAN = complex(PI2, 0.0)
        if Z.real < 0.0:
            CATAN = complex(-PI2, 0.0)
        return CATAN
    X = Z.real
    Y = Z.imag
    R2 = R*R
    if R2 == 1.0 and X == 0.0:
        xermsg((['SLATEC'], 0), (['CATAN'], 0), (['Z IS +I OR -I'], 0), ([2], 0), ([2], 0))
    if not abs(R2 - 1.0) > SQEPS_[0]:
        if abs(complex(1.0, 0.0) + Z*Z) < SQEPS_[0]:
            xermsg((['SLATEC'], 0), (['CATAN'], 0), (['ANSWER LT HALF PRECISION, Z**2 CLOSE TO -1'], 0), ([1], 0), ([1], 0))
    XANS = 0.5*atan2(2.0*X, 1.0 - R2)
    YANS = 0.25*log((R2 + 2.0*Y + 1.0)/(R2 - 2.0*Y + 1.0))
    CATAN = complex(XANS, YANS)
    return CATAN
