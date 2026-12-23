from .._rt import _common

C_SPL4 = _common('SPL4', 20)

def dy4(_U, _IDMN, _I, _J, _UYYY, _UYYYY):
    """Subsidiary to SEPX4"""
    IDMN = _IDMN[0][_IDMN[1]]
    I = _I[0][_I[1]]
    J = _J[0][_J[1]]
    UYYY_, oUYYY = _UYYY
    UYYYY_, oUYYYY = _UYYYY
    U_, oU_ = _U
    s1U = IDMN
    oU = oU_ - s1U - 1
    if J > 2 and J < C_SPL4[3] - 1:
        UYYY_[oUYYY] = (-U_[oU+I+(J - 2)*s1U] + 2.0*U_[oU+I+(J - 1)*s1U] - 2.0*U_[oU+I+(J + 1)*s1U] + U_[oU+I+(J + 2)*s1U])/C_SPL4[17]
        UYYYY_[oUYYYY] = (U_[oU+I+(J - 2)*s1U] - 4.0*U_[oU+I+(J - 1)*s1U] + 6.0*U_[oU+I+J*s1U] - 4.0*U_[oU+I+(J + 1)*s1U] + U_[oU+I+(J + 2)*s1U])/C_SPL4[19]
        return
    if J != 1:
        if J == 2:
            if C_SPL4[1] == 1:
                UYYY_[oUYYY] = (-U_[oU+I+(C_SPL4[3] - 1)*s1U] + 2.0*U_[oU+I+s1U] - 2.0*U_[oU+I+3*s1U] + U_[oU+I+4*s1U])/C_SPL4[17]
                UYYYY_[oUYYYY] = (U_[oU+I+(C_SPL4[3] - 1)*s1U] - 4.0*U_[oU+I+s1U] + 6.0*U_[oU+I+2*s1U] - 4.0*U_[oU+I+3*s1U] + U_[oU+I+4*s1U])/C_SPL4[19]
                return
            UYYY_[oUYYY] = (-(3.0*U_[oU+I+s1U]) + 10.0*U_[oU+I+2*s1U] - 12.0*U_[oU+I+3*s1U] + 6.0*U_[oU+I+4*s1U] - U_[oU+I+5*s1U])/C_SPL4[17]
            UYYYY_[oUYYYY] = (2.0*U_[oU+I+s1U] - 9.0*U_[oU+I+2*s1U] + 16.0*U_[oU+I+3*s1U] - 14.0*U_[oU+I+4*s1U] + 6.0*U_[oU+I+5*s1U] - U_[oU+I+6*s1U])/C_SPL4[19]
            return
        if J == C_SPL4[3] - 1:
            if C_SPL4[1] == 1:
                UYYY_[oUYYY] = (-U_[oU+I+(C_SPL4[3] - 3)*s1U] + 2.0*U_[oU+I+(C_SPL4[3] - 2)*s1U] - 2.0*U_[oU+I+s1U] + U_[oU+I+2*s1U])/C_SPL4[17]
                UYYYY_[oUYYYY] = (U_[oU+I+(C_SPL4[3] - 3)*s1U] - 4.0*U_[oU+I+(C_SPL4[3] - 2)*s1U] + 6.0*U_[oU+I+(C_SPL4[3] - 1)*s1U] - 4.0*U_[oU+I+s1U] + U_[oU+I+2*s1U])/C_SPL4[19]
                return
            UYYY_[oUYYY] = (U_[oU+I+(C_SPL4[3] - 4)*s1U] - 6.0*U_[oU+I+(C_SPL4[3] - 3)*s1U] + 12.0*U_[oU+I+(C_SPL4[3] - 2)*s1U] - 10.0*U_[oU+I+(C_SPL4[3] - 1)*s1U] + 3.0*U_[oU+I+C_SPL4[3]*s1U])/C_SPL4[17]
            UYYYY_[oUYYYY] = (-U_[oU+I+(C_SPL4[3] - 5)*s1U] + 6.0*U_[oU+I+(C_SPL4[3] - 4)*s1U] - 14.0*U_[oU+I+(C_SPL4[3] - 3)*s1U] + 16.0*U_[oU+I+(C_SPL4[3] - 2)*s1U] - 9.0*U_[oU+I+(C_SPL4[3] - 1)*s1U] + 2.0*U_[oU+I+C_SPL4[3]*s1U])/C_SPL4[19]
            return
        if J == C_SPL4[3]:
            UYYY_[oUYYY] = -((3.0*U_[oU+I+(C_SPL4[3] - 4)*s1U] - 14.0*U_[oU+I+(C_SPL4[3] - 3)*s1U] + 24.0*U_[oU+I+(C_SPL4[3] - 2)*s1U] - 18.0*U_[oU+I+(C_SPL4[3] - 1)*s1U] + 5.0*U_[oU+I+C_SPL4[3]*s1U])/C_SPL4[17])
            UYYYY_[oUYYYY] = (-(2.0*U_[oU+I+(C_SPL4[3] - 5)*s1U]) + 11.0*U_[oU+I+(C_SPL4[3] - 4)*s1U] - 24.0*U_[oU+I+(C_SPL4[3] - 3)*s1U] + 26.0*U_[oU+I+(C_SPL4[3] - 2)*s1U] - 14.0*U_[oU+I+(C_SPL4[3] - 1)*s1U] + 3.0*U_[oU+I+C_SPL4[3]*s1U])/C_SPL4[19]
            return
    if C_SPL4[1] == 1:
        UYYY_[oUYYY] = (-U_[oU+I+(C_SPL4[3] - 2)*s1U] + 2.0*U_[oU+I+(C_SPL4[3] - 1)*s1U] - 2.0*U_[oU+I+2*s1U] + U_[oU+I+3*s1U])/C_SPL4[17]
        UYYYY_[oUYYYY] = (U_[oU+I+(C_SPL4[3] - 2)*s1U] - 4.0*U_[oU+I+(C_SPL4[3] - 1)*s1U] + 6.0*U_[oU+I+s1U] - 4.0*U_[oU+I+2*s1U] + U_[oU+I+3*s1U])/C_SPL4[19]
        return
    UYYY_[oUYYY] = (-(5.0*U_[oU+I+s1U]) + 18.0*U_[oU+I+2*s1U] - 24.0*U_[oU+I+3*s1U] + 14.0*U_[oU+I+4*s1U] - 3.0*U_[oU+I+5*s1U])/C_SPL4[17]
    UYYYY_[oUYYYY] = (3.0*U_[oU+I+s1U] - 14.0*U_[oU+I+2*s1U] + 26.0*U_[oU+I+3*s1U] - 24.0*U_[oU+I+4*s1U] + 11.0*U_[oU+I+5*s1U] - 2.0*U_[oU+I+6*s1U])/C_SPL4[19]
    return
