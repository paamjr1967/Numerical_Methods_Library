from .._rt import _common

C_SPL4 = _common('SPL4', 20)

def minso4(_USOL, _IDMN, _ZN, _ZM, _PERTB):
    """Subsidiary to SEPX4"""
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
    IFNL = C_SPL4[2]
    JSTR = 1
    JFNL = C_SPL4[3]
    UTE = 0.0
    ETE = 0.0
    for I in range(C_SPL4[10], C_SPL4[11] + 1):
        II = I - C_SPL4[10] + 1
        for J in range(C_SPL4[12], C_SPL4[13] + 1):
            JJ = J - C_SPL4[12] + 1
            ETE = ETE + ZM_[oZM+II]*ZN_[oZN+JJ]
            UTE = UTE + USOL_[oUSOL+I+J*s1USOL]*ZM_[oZM+II]*ZN_[oZN+JJ]
    PERTRB = UTE/ETE
    for I in range(ISTR, IFNL + 1):
        for J in range(JSTR, JFNL + 1):
            USOL_[oUSOL+I+J*s1USOL] = USOL_[oUSOL+I+J*s1USOL] - PERTRB
    return
