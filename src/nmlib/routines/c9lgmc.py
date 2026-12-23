from .._rt import _pow, exp, log, sqrt
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTERM_ = [0]
BOUND_ = [0.0]
XBIG_ = [0.0]
XMAX_ = [0.0]
BERN = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 
    0.0008417508417508417, -0.0019175269175269174, 0.00641025641025641, -0.029550653594771242, 
    0.17964437236883057, -1.3924322169059011, 13.402864044168393]

def c9lgmc(_ZIN):
    """Compute the log gamma correction factor so that LOG(CGAMMA(Z)) = 0.5*LOG(2.*PI) + (Z-0.5)*LOG(Z) - Z + C9LGMC(Z)."""
    C9LGMC = complex(0.0, 0.0)
    ZIN = _ZIN[0][_ZIN[1]]
    Z = Z2INV = complex(0.0, 0.0)
    X = Y = CABSZ = 0.0
    I = NDX = 0
    if FIRST_[0]:
        NTERM_[0] = int(-(0.3*log(r1mach(([3], 0)))))
        BOUND_[0] = 0.117*NTERM_[0]*_pow(0.1*r1mach(([3], 0)), -(1.0/(2*NTERM_[0] - 1)))
        XBIG_[0] = 1.0/sqrt(r1mach(([3], 0)))
        XMAX_[0] = exp(min(log(r1mach(([2], 0))/12.0), -log(12.0*r1mach(([1], 0)))))
    FIRST_[0] = False
    Z = ZIN
    X = Z.real
    Y = Z.imag
    CABSZ = abs(Z)
    if X < 0.0 and abs(Y) < BOUND_[0]:
        xermsg((['SLATEC'], 0), (['C9LGMC'], 0), (['NOT VALID FOR NEGATIVE REAL(Z) AND SMALL ' + 'ABS(AIMAG(Z))'], 0), ([2], 0), ([2], 0))
    if CABSZ < BOUND_[0]:
        xermsg((['SLATEC'], 0), (['C9LGMC'], 0), (['NOT VALID FOR SMALL ABS(Z)'], 0), ([3], 0), ([2], 0))
    if CABSZ >= XMAX_[0]:
        C9LGMC = complex(0.0, 0.0)
        xermsg((['SLATEC'], 0), (['C9LGMC'], 0), (['Z SO BIG C9LGMC UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        return C9LGMC
    if CABSZ >= XBIG_[0]:
        C9LGMC = 1.0/(12.0*Z)
    if CABSZ >= XBIG_[0]:
        return C9LGMC
    Z2INV = 1.0/(Z*Z)
    C9LGMC = complex(0.0, 0.0)
    for I in range(1, NTERM_[0] + 1):
        NDX = NTERM_[0] + 1 - I
        C9LGMC = BERN[NDX-1] + C9LGMC*Z2INV
    C9LGMC = C9LGMC/Z
    return C9LGMC
