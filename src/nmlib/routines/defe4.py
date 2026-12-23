from .._rt import _common
from .dx4 import dx4
from .dy4 import dy4

C_SPL4 = _common('SPL4', 20)

def defe4(_COFX, _IDMN, _USOL, _GRHS):
    """Subsidiary to SEPX4"""
    IDMN = _IDMN[0][_IDMN[1]]
    XI_ = [0.0]
    AI_ = [0.0]
    BI_ = [0.0]
    CI_ = [0.0]
    UXXX_ = [0.0]
    UXXXX_ = [0.0]
    UYYY_ = [0.0]
    UYYYY_ = [0.0]
    I = J = 0
    TX = TY = 0.0
    USOL_, oUSOL_ = _USOL
    s1USOL = IDMN
    oUSOL = oUSOL_ - s1USOL - 1
    GRHS_, oGRHS_ = _GRHS
    s1GRHS = IDMN
    oGRHS = oGRHS_ - s1GRHS - 1
    for I in range(C_SPL4[10], C_SPL4[11] + 1):
        XI_[0] = C_SPL4[4] + (I - 1)*C_SPL4[14]
        _COFX((XI_, 0), (AI_, 0), (BI_, 0), (CI_, 0))
        for J in range(C_SPL4[12], C_SPL4[13] + 1):
            dx4(_USOL, _IDMN, ([I], 0), ([J], 0), (UXXX_, 0), (UXXXX_, 0))
            dy4(_USOL, _IDMN, ([I], 0), ([J], 0), (UYYY_, 0), (UYYYY_, 0))
            TX = AI_[0]*UXXXX_[0]/12.0 + BI_[0]*UXXX_[0]/6.0
            TY = UYYYY_[0]/12.0
            if not (C_SPL4[0] == 1 or I > 1 and I < C_SPL4[2]):
                TX = AI_[0]/3.0*(UXXXX_[0]/4.0 + UXXX_[0]/C_SPL4[14])
            if not (C_SPL4[1] == 1 or J > 1 and J < C_SPL4[3]):
                TY = (UYYYY_[0]/4.0 + UYYY_[0]/C_SPL4[15])/3.0
            GRHS_[oGRHS+I+J*s1GRHS] = GRHS_[oGRHS+I+J*s1GRHS] + C_SPL4[15]*C_SPL4[15]*(C_SPL4[14]*C_SPL4[14]*TX + C_SPL4[15]*C_SPL4[15]*TY)
    for I in range(C_SPL4[10], C_SPL4[11] + 1):
        for J in range(C_SPL4[12], C_SPL4[13] + 1):
            USOL_[oUSOL+I+J*s1USOL] = GRHS_[oGRHS+I+J*s1GRHS]
    return
