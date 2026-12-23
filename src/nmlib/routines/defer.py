from .._rt import _common
from .dx import dx
from .dy import dy

C_SPLPCM = _common('SPLPCM', 20)

def defer(_COFX, _COFY, _IDMN, _USOL, _GRHS):
    """Subsidiary to SEPELI"""
    IDMN = _IDMN[0][_IDMN[1]]
    YJ_ = [0.0]
    DJ_ = [0.0]
    EJ_ = [0.0]
    FJ_ = [0.0]
    XI_ = [0.0]
    AI_ = [0.0]
    BI_ = [0.0]
    CI_ = [0.0]
    UXXX_ = [0.0]
    UXXXX_ = [0.0]
    UYYY_ = [0.0]
    UYYYY_ = [0.0]
    J = I = 0
    TX = TY = 0.0
    USOL_, oUSOL_ = _USOL
    s1USOL = IDMN
    oUSOL = oUSOL_ - s1USOL - 1
    GRHS_, oGRHS_ = _GRHS
    s1GRHS = IDMN
    oGRHS = oGRHS_ - s1GRHS - 1
    for J in range(C_SPLPCM[12], C_SPLPCM[13] + 1):
        YJ_[0] = C_SPLPCM[6] + (J - 1)*C_SPLPCM[15]
        _COFY((YJ_, 0), (DJ_, 0), (EJ_, 0), (FJ_, 0))
        for I in range(C_SPLPCM[10], C_SPLPCM[11] + 1):
            XI_[0] = C_SPLPCM[4] + (I - 1)*C_SPLPCM[14]
            _COFX((XI_, 0), (AI_, 0), (BI_, 0), (CI_, 0))
            dx(_USOL, _IDMN, ([I], 0), ([J], 0), (UXXX_, 0), (UXXXX_, 0))
            dy(_USOL, _IDMN, ([I], 0), ([J], 0), (UYYY_, 0), (UYYYY_, 0))
            TX = AI_[0]*UXXXX_[0]/12.0 + BI_[0]*UXXX_[0]/6.0
            TY = DJ_[0]*UYYYY_[0]/12.0 + EJ_[0]*UYYY_[0]/6.0
            if not (C_SPLPCM[0] == 1 or I > 1 and I < C_SPLPCM[2]):
                TX = AI_[0]/3.0*(UXXXX_[0]/4.0 + UXXX_[0]/C_SPLPCM[14])
            if not (C_SPLPCM[1] == 1 or J > 1 and J < C_SPLPCM[3]):
                TY = DJ_[0]/3.0*(UYYYY_[0]/4.0 + UYYY_[0]/C_SPLPCM[15])
            GRHS_[oGRHS+I+J*s1GRHS] = GRHS_[oGRHS+I+J*s1GRHS] + C_SPLPCM[14]*C_SPLPCM[14]*TX + C_SPLPCM[15]*C_SPLPCM[15]*TY
    for I in range(C_SPLPCM[10], C_SPLPCM[11] + 1):
        for J in range(C_SPLPCM[12], C_SPLPCM[13] + 1):
            USOL_[oUSOL+I+J*s1USOL] = GRHS_[oGRHS+I+J*s1GRHS]
    return
