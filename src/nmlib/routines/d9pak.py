from .d1mach import d1mach
from .d9upak import d9upak
from .i1mach import i1mach
from .xermsg import xermsg

A1N210 = 3.321928094887362
FIRST_ = [True]
NMIN_ = [0]
NMAX_ = [0]

def d9pak(_Y, _N):
    """Pack a base 2 exponent into a floating point number."""
    D9PAK_ = [0.0]
    Y = _Y[0][_Y[1]]
    N = _N[0][_N[1]]
    NY_ = [0]
    A1N2B = 0.0
    NSUM = 0
    if FIRST_[0]:
        A1N2B = 1.0
        if i1mach(([10], 0)) != 2:
            A1N2B = d1mach(([5], 0))*A1N210
        NMIN_[0] = int(A1N2B*i1mach(([15], 0)))
        NMAX_[0] = int(A1N2B*i1mach(([16], 0)))
    FIRST_[0] = False
    d9upak(_Y, (D9PAK_, 0), (NY_, 0))
    NSUM = N + NY_[0]
    if NSUM < NMIN_[0]:
        xermsg((['SLATEC'], 0), (['D9PAK'], 0), (['PACKED NUMBER UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        D9PAK_[0] = 0.0
        return D9PAK_[0]
    if NSUM > NMAX_[0]:
        xermsg((['SLATEC'], 0), (['D9PAK'], 0), (['PACKED NUMBER OVERFLOWS'], 0), ([1], 0), ([2], 0))
    if NSUM == 0:
        return D9PAK_[0]
    if not NSUM > 0:
        while True:
            D9PAK_[0] = 0.5*D9PAK_[0]
            NSUM = NSUM + 1
            if NSUM != 0:
                continue
            break
        return D9PAK_[0]
    while True:
        D9PAK_[0] = 2.0*D9PAK_[0]
        NSUM = NSUM - 1
        if NSUM != 0:
            continue
        break
    return D9PAK_[0]
