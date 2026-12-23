from .._rt import _common

C_SPLPCM = _common('SPLPCM', 20)

def minsol(_USOL, _IDMN, _ZN, _ZM, _PERTB):
    """Subsidiary to SEPELI"""
    IDMN = _IDMN[0][_IDMN[1]]
    PERTB = _PERTB[0][_PERTB[1]]
    ISTR = IFNL = JSTR = JFNL = I = II = J = JJ = 0
    UTE = ETE = PERTRB = 0.0
    USOL_, oUSOL_ = _USOL
    s1USOL = IDMN
    oUSOL = oUSOL_ - s1USOL - 1
    ZN_, oZN_ = _ZN
    oZN = oZN_ - 1
    ZM_, oZM_ = _ZM
    oZM = oZM_ - 1
    ISTR = 1
    IFNL = C_SPLPCM[2]
    JSTR = 1
    JFNL = C_SPLPCM[3]
    UTE = 0.0
    ETE = 0.0
    for I in range(C_SPLPCM[10], C_SPLPCM[11] + 1):
        II = I - C_SPLPCM[10] + 1
        for J in range(C_SPLPCM[12], C_SPLPCM[13] + 1):
            JJ = J - C_SPLPCM[12] + 1
            ETE = ETE + ZM_[oZM+II]*ZN_[oZN+JJ]
            UTE = UTE + USOL_[oUSOL+I+J*s1USOL]*ZM_[oZM+II]*ZN_[oZN+JJ]
    PERTRB = UTE/ETE
    for I in range(ISTR, IFNL + 1):
        for J in range(JSTR, JFNL + 1):
            USOL_[oUSOL+I+J*s1USOL] = USOL_[oUSOL+I+J*s1USOL] - PERTRB
    return
