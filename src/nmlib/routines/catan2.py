from .._rt import _sign
from .catan import catan
from .xermsg import xermsg

PI = 3.141592653589793

def catan2(_CSN, _CCS):
    """Compute the complex arc tangent in the proper quadrant."""
    CATAN2 = complex(0.0, 0.0)
    CSN = _CSN[0][_CSN[1]]
    CCS = _CCS[0][_CCS[1]]
    if abs(CCS) == 0.0:
        if abs(CSN) == 0.0:
            xermsg((['SLATEC'], 0), (['CATAN2'], 0), (['CALLED WITH BOTH ARGUMENTS ZERO'], 0), ([1], 0), ([2], 0))
        CATAN2 = complex(_sign(0.5*PI, CSN.real), 0.0)
        return CATAN2
    CATAN2 = catan(([CSN/CCS], 0))
    if CCS.real < 0.0:
        CATAN2 = CATAN2 + PI
    if CATAN2.real > PI:
        CATAN2 = CATAN2 - 2.0*PI
    return CATAN2
