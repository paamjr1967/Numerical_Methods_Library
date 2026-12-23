from .._rt import _common

C_SPLPCM = _common('SPLPCM', 20)

def orthog(_USOL, _IDMN, _ZN, _ZM, _PERTRB):
    """Subsidiary to SEPELI"""
    IDMN = _IDMN[0][_IDMN[1]]
    PERTRB_, oPERTRB = _PERTRB
    ISTR = IFNL = JSTR = JFNL = I = II = J = JJ = 0
    UTE = ETE = 0.0
    USOL_, oUSOL_ = _USOL
    s1USOL = IDMN
    oUSOL = oUSOL_ - s1USOL - 1
    ZN_, oZN_ = _ZN
    oZN = oZN_ - 1
    ZM_, oZM_ = _ZM
    oZM = oZM_ - 1
    ISTR = C_SPLPCM[10]
    IFNL = C_SPLPCM[11]
    JSTR = C_SPLPCM[12]
    JFNL = C_SPLPCM[13]
    UTE = 0.0
    ETE = 0.0
    for I in range(C_SPLPCM[10], C_SPLPCM[11] + 1):
        II = I - C_SPLPCM[10] + 1
        for J in range(C_SPLPCM[12], C_SPLPCM[13] + 1):
            JJ = J - C_SPLPCM[12] + 1
            ETE = ETE + ZM_[oZM+II]*ZN_[oZN+JJ]
            UTE = UTE + USOL_[oUSOL+I+J*s1USOL]*ZM_[oZM+II]*ZN_[oZN+JJ]
    PERTRB_[oPERTRB] = UTE/ETE
    for I in range(ISTR, IFNL + 1):
        for J in range(JSTR, JFNL + 1):
            USOL_[oUSOL+I+J*s1USOL] = USOL_[oUSOL+I+J*s1USOL] - PERTRB_[oPERTRB]
    return
