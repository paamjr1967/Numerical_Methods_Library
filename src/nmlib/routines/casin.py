from .._rt import clog, csqrt, log, sqrt
from .r1mach import r1mach

CI = complex(0.0, 1.0)
FIRST_ = [True]
PI2 = 1.5707963267948966
PI = 3.141592653589793
NTERMS_ = [0]
RMIN_ = [0.0]

def casin(_ZINP):
    """Compute the complex arc sine."""
    CASIN = complex(0.0, 0.0)
    ZINP = _ZINP[0][_ZINP[1]]
    Z = Z2 = SQZP1 = complex(0.0, 0.0)
    R = TWOI = 0.0
    I = 0
    if FIRST_[0]:
        NTERMS_[0] = int(-(0.4343*log(r1mach(([3], 0)))))
        RMIN_[0] = sqrt(6.0*r1mach(([3], 0)))
    FIRST_[0] = False
    Z = ZINP
    R = abs(Z)
    if R > 0.1:
        if ZINP.real < 0.0:
            Z = -ZINP
        SQZP1 = csqrt(Z + 1.0)
        if SQZP1.imag < 0.0:
            SQZP1 = -SQZP1
        CASIN = PI2 - CI*clog(Z + SQZP1*csqrt(Z - 1.0))
        if CASIN.real > PI2:
            CASIN = PI - CASIN
        if CASIN.real <= -PI2:
            CASIN = -PI - CASIN
        if ZINP.real < 0.0:
            CASIN = -CASIN
        return CASIN
    CASIN = Z
    if R < RMIN_[0]:
        return CASIN
    CASIN = complex(0.0, 0.0)
    Z2 = Z*Z
    for I in range(1, NTERMS_[0] + 1):
        TWOI = float(2*(NTERMS_[0] - I) + 1)
        CASIN = 1.0/TWOI + TWOI*CASIN*Z2/(TWOI + 1.0)
    CASIN = Z*CASIN
    return CASIN
