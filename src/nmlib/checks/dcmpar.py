from .._rt import _common

C_DCHECK = _common('DCHECK', 19)

def dcmpar(_ICNT, _ITEST):
    """Compare values in COMMON block DCHECK for quick check routine DPFITT."""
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
    SS = C_DCHECK[13] - C_DCHECK[0]
    NRDP = C_DCHECK[15] - C_DCHECK[16]
    RPP = C_DCHECK[12] - C_DCHECK[11]
    IERPP = C_DCHECK[17] - C_DCHECK[18]
    if abs(SS) <= C_DCHECK[14] or ICNT_[oICNT] <= 2 or ICNT_[oICNT] >= 6:
        ITEMP[0] = 1
    if abs(NRDP) == 0:
        ITEMP[1] = 1
    if ICNT_[oICNT] == 2:
        ITEMP[1] = 1
    if abs(RPP) <= C_DCHECK[14]:
        ITEMP[2] = 1
    if abs(IERPP) == 0:
        ITEMP[3] = 1
    ITEST_[oITEST+ICNT_[oICNT]] = ITEMP[0]*ITEMP[1]*ITEMP[2]*ITEMP[3]
    return
