from .._rt import _common, _idiv, _ipow
from .i1mach import i1mach
from .xermsg import xermsg

C_MPCOM = _common('MPCOM', 35)

def mpblas(_I1):
    """Subsidiary to DQDOTA and DQDOTI"""
    I1_, oI1 = _I1
    MPBEXP = 0
    I1_[oI1] = 1
    MPBEXP = _idiv(i1mach(([8], 0)), 2) - 2
    C_MPCOM[0] = _ipow(2, MPBEXP)
    C_MPCOM[3] = i1mach(([4], 0))
    C_MPCOM[1] = _idiv(2*i1mach(([14], 0)) + MPBEXP - 1, MPBEXP)
    C_MPCOM[4] = C_MPCOM[1] + 4
    if C_MPCOM[4] > 30:
        xermsg((['SLATEC'], 0), (['MPBLAS'], 0), (['Array space not sufficient for Quad Precision 2x ' + 'Double Precision, Proceeding.'], 0), ([1], 0), ([1], 0))
        C_MPCOM[1] = 26
        C_MPCOM[4] = 30
    C_MPCOM[2] = min(32767, _idiv(i1mach(([9], 0)), 4) - 1)
    return
