from .._rt import exp, log
from .d1mach import d1mach
from .dbskes import dbskes
from .xermsg import xermsg

XMAX_ = [0.0]

def dbesks(_XNU, _X, _NIN, _BK):
    """Compute a sequence of modified Bessel functions of the third kind of fractional order."""
    XNU = _XNU[0][_XNU[1]]
    X = _X[0][_X[1]]
    NIN = _NIN[0][_NIN[1]]
    EXPXI = 0.0
    N = I = 0
    BK_, oBK_ = _BK
    oBK = oBK_ - 1
    if XMAX_[0] == 0.0:
        XMAX_[0] = -log(d1mach(([1], 0)))
    if X > XMAX_[0]:
        xermsg((['SLATEC'], 0), (['DBESKS'], 0), (['X SO BIG BESSEL K UNDERFLOWS'], 0), ([1], 0), ([2], 0))
    dbskes(_XNU, _X, _NIN, _BK)
    EXPXI = exp(-X)
    N = abs(NIN)
    for I in range(1, N + 1):
        BK_[oBK+I] = EXPXI*BK_[oBK+I]
    return
