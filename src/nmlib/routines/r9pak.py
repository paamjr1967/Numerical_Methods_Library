from .i1mach import i1mach
from .r1mach import r1mach
from .r9upak import r9upak
from .xermsg import xermsg

FIRST_ = [True]
NMIN_ = [0]
NMAX_ = [0]
A1N210 = 3.321928094887362

def r9pak(_Y, _N):
    """Pack a base 2 exponent into a floating point number."""
    R9PAK_ = [0.0]
    Y = _Y[0][_Y[1]]
    N = _N[0][_N[1]]
    NY_ = [0]
    A1N2B = 0.0
    NSUM = 0
    if FIRST_[0]:
        A1N2B = 1.0
        if i1mach(([10], 0)) != 2:
            A1N2B = r1mach(([5], 0))*A1N210
        NMIN_[0] = int(A1N2B*i1mach(([12], 0)))
        NMAX_[0] = int(A1N2B*i1mach(([13], 0)))
    FIRST_[0] = False
    r9upak(_Y, (R9PAK_, 0), (NY_, 0))
    NSUM = N + NY_[0]
    if NSUM < NMIN_[0]:
        xermsg((['SLATEC'], 0), (['R9PAK'], 0), (['PACKED NUMBER UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        R9PAK_[0] = 0.0
        return R9PAK_[0]
    if NSUM > NMAX_[0]:
        xermsg((['SLATEC'], 0), (['R9PAK'], 0), (['PACKED NUMBER OVERFLOWS'], 0), ([2], 0), ([2], 0))
    if NSUM == 0:
        return R9PAK_[0]
    if not NSUM > 0:
        while True:
            R9PAK_[0] = 0.5*R9PAK_[0]
            NSUM = NSUM + 1
            if NSUM != 0:
                continue
            break
        return R9PAK_[0]
    while True:
        R9PAK_[0] = 2.0*R9PAK_[0]
        NSUM = NSUM - 1
        if NSUM != 0:
            continue
        break
    return R9PAK_[0]
