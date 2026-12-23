from .._rt import _common, _io
from ..routines.d1mach import d1mach

C_COMBLA = _common('COMBLA', 7)
RELEPS_ = [0.0]

def dtest(_LEN, _DCOMP, _DTRUE, _DSIZE, _DFAC, _KPRINT):
    """Compare arrays DCOMP and DTRUE."""
    LEN = _LEN[0][_LEN[1]]
    DFAC = _DFAC[0][_DFAC[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    DD = 0.0
    I = 0
    DCOMP_, oDCOMP_ = _DCOMP
    oDCOMP = oDCOMP_ - 1
    DTRUE_, oDTRUE_ = _DTRUE
    oDTRUE = oDTRUE_ - 1
    DSIZE_, oDSIZE_ = _DSIZE
    oDSIZE = oDSIZE_ - 1
    if RELEPS_[0] == 0.0:
        RELEPS_[0] = d1mach(([4], 0))
    for I in range(1, LEN + 1):
        DD = abs(DCOMP_[oDCOMP+I] - DTRUE_[oDTRUE+I])
        if DFAC*DD > abs(DSIZE_[oDSIZE+I])*RELEPS_[0]:
            if C_COMBLA[6]:
                C_COMBLA[6] = False
                if KPRINT >= 3:
                    _io.write(C_COMBLA[0], "'+', 39X, 'FAIL'", [])
                    _io.write(C_COMBLA[0], "'0CASE  N INCX INCY MODE  I', 29X, 'COMP(I)', 29X,                'TRUE(I)', 2X, 'DIFFERENCE', 5X, 'SIZE(I)' / 1X", [])
            if KPRINT >= 3:
                _io.write(C_COMBLA[0], '1X, I4, I3, 3I5, I3, 2D36.18, 2D12.4', [C_COMBLA[1], C_COMBLA[2], C_COMBLA[3], C_COMBLA[4], C_COMBLA[5], I, DCOMP_[oDCOMP+I], DTRUE_[oDTRUE+I], DD, DSIZE_[oDSIZE+I]])
    return
