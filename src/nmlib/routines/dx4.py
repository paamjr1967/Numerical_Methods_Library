from .._rt import _common

C_SPL4 = _common('SPL4', 20)

def dx4(_U, _IDMN, _I, _J, _UXXX, _UXXXX):
    """Subsidiary to SEPX4"""
    IDMN = _IDMN[0][_IDMN[1]]
    I = _I[0][_I[1]]
    J = _J[0][_J[1]]
    UXXX_, oUXXX = _UXXX
    UXXXX_, oUXXXX = _UXXXX
    U_, oU_ = _U
    s1U = IDMN
    oU = oU_ - s1U - 1
    if I > 2 and I < C_SPL4[2] - 1:
        UXXX_[oUXXX] = (-U_[oU+I+J*s1U-2] + 2.0*U_[oU+I+J*s1U-1] - 2.0*U_[oU+I+J*s1U+1] + U_[oU+I+J*s1U+2])/C_SPL4[16]
        UXXXX_[oUXXXX] = (U_[oU+I+J*s1U-2] - 4.0*U_[oU+I+J*s1U-1] + 6.0*U_[oU+I+J*s1U] - 4.0*U_[oU+I+J*s1U+1] + U_[oU+I+J*s1U+2])/C_SPL4[18]
        return
    if I != 1:
        if I == 2:
            if C_SPL4[0] == 1:
                UXXX_[oUXXX] = (-U_[oU+C_SPL4[2]+J*s1U-1] + 2.0*U_[oU+J*s1U+1] - 2.0*U_[oU+J*s1U+3] + U_[oU+J*s1U+4])/C_SPL4[16]
                UXXXX_[oUXXXX] = (U_[oU+C_SPL4[2]+J*s1U-1] - 4.0*U_[oU+J*s1U+1] + 6.0*U_[oU+J*s1U+2] - 4.0*U_[oU+J*s1U+3] + U_[oU+J*s1U+4])/C_SPL4[18]
                return
            UXXX_[oUXXX] = (-(3.0*U_[oU+J*s1U+1]) + 10.0*U_[oU+J*s1U+2] - 12.0*U_[oU+J*s1U+3] + 6.0*U_[oU+J*s1U+4] - U_[oU+J*s1U+5])/C_SPL4[16]
            UXXXX_[oUXXXX] = (2.0*U_[oU+J*s1U+1] - 9.0*U_[oU+J*s1U+2] + 16.0*U_[oU+J*s1U+3] - 14.0*U_[oU+J*s1U+4] + 6.0*U_[oU+J*s1U+5] - U_[oU+J*s1U+6])/C_SPL4[18]
            return
        if I == C_SPL4[2] - 1:
            if C_SPL4[0] == 1:
                UXXX_[oUXXX] = (-U_[oU+C_SPL4[2]+J*s1U-3] + 2.0*U_[oU+C_SPL4[2]+J*s1U-2] - 2.0*U_[oU+J*s1U+1] + U_[oU+J*s1U+2])/C_SPL4[16]
                UXXXX_[oUXXXX] = (U_[oU+C_SPL4[2]+J*s1U-3] - 4.0*U_[oU+C_SPL4[2]+J*s1U-2] + 6.0*U_[oU+C_SPL4[2]+J*s1U-1] - 4.0*U_[oU+J*s1U+1] + U_[oU+J*s1U+2])/C_SPL4[18]
                return
            UXXX_[oUXXX] = (U_[oU+C_SPL4[2]+J*s1U-4] - 6.0*U_[oU+C_SPL4[2]+J*s1U-3] + 12.0*U_[oU+C_SPL4[2]+J*s1U-2] - 10.0*U_[oU+C_SPL4[2]+J*s1U-1] + 3.0*U_[oU+C_SPL4[2]+J*s1U])/C_SPL4[16]
            UXXXX_[oUXXXX] = (-U_[oU+C_SPL4[2]+J*s1U-5] + 6.0*U_[oU+C_SPL4[2]+J*s1U-4] - 14.0*U_[oU+C_SPL4[2]+J*s1U-3] + 16.0*U_[oU+C_SPL4[2]+J*s1U-2] - 9.0*U_[oU+C_SPL4[2]+J*s1U-1] + 2.0*U_[oU+C_SPL4[2]+J*s1U])/C_SPL4[18]
            return
        if I == C_SPL4[2]:
            UXXX_[oUXXX] = -((3.0*U_[oU+C_SPL4[2]+J*s1U-4] - 14.0*U_[oU+C_SPL4[2]+J*s1U-3] + 24.0*U_[oU+C_SPL4[2]+J*s1U-2] - 18.0*U_[oU+C_SPL4[2]+J*s1U-1] + 5.0*U_[oU+C_SPL4[2]+J*s1U])/C_SPL4[16])
            UXXXX_[oUXXXX] = (-(2.0*U_[oU+C_SPL4[2]+J*s1U-5]) + 11.0*U_[oU+C_SPL4[2]+J*s1U-4] - 24.0*U_[oU+C_SPL4[2]+J*s1U-3] + 26.0*U_[oU+C_SPL4[2]+J*s1U-2] - 14.0*U_[oU+C_SPL4[2]+J*s1U-1] + 3.0*U_[oU+C_SPL4[2]+J*s1U])/C_SPL4[18]
            return
    if C_SPL4[0] == 1:
        UXXX_[oUXXX] = (-U_[oU+C_SPL4[2]+J*s1U-2] + 2.0*U_[oU+C_SPL4[2]+J*s1U-1] - 2.0*U_[oU+J*s1U+2] + U_[oU+J*s1U+3])/C_SPL4[16]
        UXXXX_[oUXXXX] = (U_[oU+C_SPL4[2]+J*s1U-2] - 4.0*U_[oU+C_SPL4[2]+J*s1U-1] + 6.0*U_[oU+J*s1U+1] - 4.0*U_[oU+J*s1U+2] + U_[oU+J*s1U+3])/C_SPL4[18]
        return
    UXXX_[oUXXX] = (-(5.0*U_[oU+J*s1U+1]) + 18.0*U_[oU+J*s1U+2] - 24.0*U_[oU+J*s1U+3] + 14.0*U_[oU+J*s1U+4] - 3.0*U_[oU+J*s1U+5])/C_SPL4[16]
    UXXXX_[oUXXXX] = (3.0*U_[oU+J*s1U+1] - 14.0*U_[oU+J*s1U+2] + 26.0*U_[oU+J*s1U+3] - 24.0*U_[oU+J*s1U+4] + 11.0*U_[oU+J*s1U+5] - 2.0*U_[oU+J*s1U+6])/C_SPL4[18]
    return
