from .._rt import _common, _io
from ..routines.r1mach import r1mach

C_COMBLA = _common('COMBLA', 7)
RELEPS_ = [0.0]

def stest(_LEN, _SCOMP, _STRUE, _SSIZE, _SFAC, _KPRINT):
    """Compare arrays SCOMP and STRUE."""
    LEN = _LEN[0][_LEN[1]]
    SFAC = _SFAC[0][_SFAC[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    SD = 0.0
    I = 0
    SCOMP_, oSCOMP_ = _SCOMP
    oSCOMP = oSCOMP_ - 1
    STRUE_, oSTRUE_ = _STRUE
    oSTRUE = oSTRUE_ - 1
    SSIZE_, oSSIZE_ = _SSIZE
    oSSIZE = oSSIZE_ - 1
    if RELEPS_[0] == 0.0:
        RELEPS_[0] = r1mach(([4], 0))
    for I in range(1, LEN + 1):
        SD = abs(SCOMP_[oSCOMP+I] - STRUE_[oSTRUE+I])
        if SFAC*SD > abs(SSIZE_[oSSIZE+I])*RELEPS_[0]:
            if C_COMBLA[6]:
                C_COMBLA[6] = False
                if KPRINT >= 3:
                    _io.write(C_COMBLA[0], "'+', 39X, 'FAIL'", [])
                    _io.write(C_COMBLA[0], "'0CASE  N INCX INCY MODE  I', 29X, 'COMP(I)', 29X,                'TRUE(I)', 2X, 'DIFFERENCE', 5X, 'SIZE(I)' / 1X", [])
            if KPRINT >= 3:
                _io.write(C_COMBLA[0], '1X, I4, I3, 3I5, I3, 2E36.8, 2E12.4', [C_COMBLA[1], C_COMBLA[2], C_COMBLA[3], C_COMBLA[4], C_COMBLA[5], I, SCOMP_[oSCOMP+I], STRUE_[oSTRUE+I], SD, SSIZE_[oSSIZE+I]])
    return
