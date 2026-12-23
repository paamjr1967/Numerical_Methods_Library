from .._rt import sqrt

ONE = 1.0
P5 = 0.5
P25 = 0.25
ZERO = 0.0

def rwupdt(_N, _R, _LDR, _W, _B, _ALPHA, _COS, _SIN):
    """Subsidiary to SNLS1 and SNLS1E"""
    N = _N[0][_N[1]]
    LDR = _LDR[0][_LDR[1]]
    ALPHA_, oALPHA = _ALPHA
    I = J = JM1 = 0
    COTAN = ROWJ = TAN = TEMP = 0.0
    R_, oR_ = _R
    s1R = LDR
    oR = oR_ - s1R - 1
    W_, oW_ = _W
    oW = oW_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    COS_, oCOS_ = _COS
    oCOS = oCOS_ - 1
    SIN_, oSIN_ = _SIN
    oSIN = oSIN_ - 1
    for J in range(1, N + 1):
        ROWJ = W_[oW+J]
        JM1 = J - 1
        if not JM1 < 1:
            for I in range(1, JM1 + 1):
                TEMP = COS_[oCOS+I]*R_[oR+I+J*s1R] + SIN_[oSIN+I]*ROWJ
                ROWJ = -(SIN_[oSIN+I]*R_[oR+I+J*s1R]) + COS_[oCOS+I]*ROWJ
                R_[oR+I+J*s1R] = TEMP
        COS_[oCOS+J] = ONE
        SIN_[oSIN+J] = ZERO
        if ROWJ != ZERO:
            if not abs(R_[oR+J+J*s1R]) >= abs(ROWJ):
                COTAN = R_[oR+J+J*s1R]/ROWJ
                SIN_[oSIN+J] = P5/sqrt(P25 + P25*(COTAN*COTAN))
                COS_[oCOS+J] = SIN_[oSIN+J]*COTAN
            else:
                TAN = ROWJ/R_[oR+J+J*s1R]
                COS_[oCOS+J] = P5/sqrt(P25 + P25*(TAN*TAN))
                SIN_[oSIN+J] = COS_[oCOS+J]*TAN
            R_[oR+J+J*s1R] = COS_[oCOS+J]*R_[oR+J+J*s1R] + SIN_[oSIN+J]*ROWJ
            TEMP = COS_[oCOS+J]*B_[oB+J] + SIN_[oSIN+J]*ALPHA_[oALPHA]
            ALPHA_[oALPHA] = -(SIN_[oSIN+J]*B_[oB+J]) + COS_[oCOS+J]*ALPHA_[oALPHA]
            B_[oB+J] = TEMP
    return
