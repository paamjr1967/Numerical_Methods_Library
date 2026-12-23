from .._rt import _common

C_DEBDF1 = _common('DEBDF1', 251)
LENILS = 33
LENRLS = 218

def svco(_RSAV, _ISAV):
    """Subsidiary to DEBDF"""
    I = 0
    RSAV_, oRSAV_ = _RSAV
    oRSAV = oRSAV_ - 1
    ISAV_, oISAV_ = _ISAV
    oISAV = oISAV_ - 1
    for I in range(1, LENRLS + 1):
        RSAV_[oRSAV+I] = C_DEBDF1[I-1]
    for I in range(1, LENILS + 1):
        ISAV_[oISAV+I] = C_DEBDF1[I+217]
    return
