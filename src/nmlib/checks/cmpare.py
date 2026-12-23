from .._rt import _common

C_CHECK = _common('CHECK', 19)

def cmpare(_ICNT, _ITEST):
    """Compare values in COMMON block CHECK for quick check routine PFITQX."""
    ICNT_, oICNT = _ICNT
    RPP = SS = 0.0
    IERPP = NRDP = 0
    ITEST_, oITEST_ = _ITEST
    oITEST = oITEST_ - 1
    ITEMP = [0]*304
    ICNT_[oICNT] = ICNT_[oICNT] + 1
    ITEMP[0] = 0
    ITEMP[1] = 0
    ITEMP[2] = 0
    ITEMP[3] = 0
    SS = C_CHECK[13] - C_CHECK[0]
    NRDP = C_CHECK[15] - C_CHECK[16]
    RPP = C_CHECK[12] - C_CHECK[11]
    IERPP = C_CHECK[17] - C_CHECK[18]
    if abs(SS) <= C_CHECK[14] or ICNT_[oICNT] <= 2 or ICNT_[oICNT] >= 6:
        ITEMP[0] = 1
    if abs(NRDP) == 0:
        ITEMP[1] = 1
    if abs(RPP) <= C_CHECK[14]:
        ITEMP[2] = 1
    if abs(IERPP) == 0:
        ITEMP[3] = 1
    ITEST_[oITEST+ICNT_[oICNT]] = ITEMP[0]*ITEMP[1]*ITEMP[2]*ITEMP[3]
    return
