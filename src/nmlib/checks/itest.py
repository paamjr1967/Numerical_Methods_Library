from .._rt import _common, _io

C_COMBLA = _common('COMBLA', 7)

def itest(_LEN, _ICOMP, _ITRUE, _KPRINT):
    """Compare arrays ICOMP and ITRUE."""
    LEN = _LEN[0][_LEN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    I = ID = 0
    ICOMP_, oICOMP_ = _ICOMP
    oICOMP = oICOMP_ - 1
    ITRUE_, oITRUE_ = _ITRUE
    oITRUE = oITRUE_ - 1
    for I in range(1, LEN + 1):
        if ICOMP_[oICOMP+I] != ITRUE_[oITRUE+I]:
            if C_COMBLA[6]:
                C_COMBLA[6] = False
                if KPRINT >= 3:
                    _io.write(C_COMBLA[0], "'+', 39X, 'FAIL'", [])
                    _io.write(C_COMBLA[0], "'0CASE  N INCX INCY MODE  I', 29X, 'COMP(I)', 29X,                'TRUE(I)', 2X, 'DIFFERENCE' / 1X", [])
            if KPRINT >= 3:
                ID = ICOMP_[oICOMP+I] - ITRUE_[oITRUE+I]
                _io.write(C_COMBLA[0], '1X, I4, I3, 3I5, I3, 2I36, I12', [C_COMBLA[1], C_COMBLA[2], C_COMBLA[3], C_COMBLA[4], C_COMBLA[5], I, ICOMP_[oICOMP+I], ITRUE_[oITRUE+I], ID])
    return
