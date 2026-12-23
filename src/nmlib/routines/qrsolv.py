from .._rt import sqrt

P5 = 0.5
P25 = 0.25
ZERO = 0.0

def qrsolv(_N, _R, _LDR, _IPVT, _DIAG, _QTB, _X, _SIGMA, _WA):
    """Subsidiary to SNLS1 and SNLS1E"""
    N = _N[0][_N[1]]
    LDR = _LDR[0][_LDR[1]]
    I = J = JP1 = K = KP1 = L = NSING = 0
    COS = COTAN = QTBPJ = SIN = SUM = TAN = TEMP = 0.0
    R_, oR_ = _R
    s1R = LDR
    oR = oR_ - s1R - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    QTB_, oQTB_ = _QTB
    oQTB = oQTB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    SIGMA_, oSIGMA_ = _SIGMA
    oSIGMA = oSIGMA_ - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    _r1 = range(1, N + 1)
    for J in _r1:
        for I in range(J, N + 1):
            R_[oR+I+J*s1R] = R_[oR+J+I*s1R]
        X_[oX+J] = R_[oR+J+J*s1R]
        WA_[oWA+J] = QTB_[oQTB+J]
    else: J = _r1.start + len(_r1)*_r1.step
    _r2 = range(1, N + 1)
    for J in _r2:
        L = IPVT_[oIPVT+J]
        if DIAG_[oDIAG+L] != ZERO:
            for K in range(J, N + 1):
                SIGMA_[oSIGMA+K] = ZERO
            SIGMA_[oSIGMA+J] = DIAG_[oDIAG+L]
            QTBPJ = ZERO
            for K in range(J, N + 1):
                if SIGMA_[oSIGMA+K] != ZERO:
                    if not abs(R_[oR+K+K*s1R]) >= abs(SIGMA_[oSIGMA+K]):
                        COTAN = R_[oR+K+K*s1R]/SIGMA_[oSIGMA+K]
                        SIN = P5/sqrt(P25 + P25*(COTAN*COTAN))
                        COS = SIN*COTAN
                    else:
                        TAN = SIGMA_[oSIGMA+K]/R_[oR+K+K*s1R]
                        COS = P5/sqrt(P25 + P25*(TAN*TAN))
                        SIN = COS*TAN
                    R_[oR+K+K*s1R] = COS*R_[oR+K+K*s1R] + SIN*SIGMA_[oSIGMA+K]
                    TEMP = COS*WA_[oWA+K] + SIN*QTBPJ
                    QTBPJ = -(SIN*WA_[oWA+K]) + COS*QTBPJ
                    WA_[oWA+K] = TEMP
                    KP1 = K + 1
                    if N < KP1:
                        continue
                    for I in range(KP1, N + 1):
                        TEMP = COS*R_[oR+I+K*s1R] + SIN*SIGMA_[oSIGMA+I]
                        SIGMA_[oSIGMA+I] = -(SIN*R_[oR+I+K*s1R]) + COS*SIGMA_[oSIGMA+I]
                        R_[oR+I+K*s1R] = TEMP
        SIGMA_[oSIGMA+J] = R_[oR+J+J*s1R]
        R_[oR+J+J*s1R] = X_[oX+J]
    else: J = _r2.start + len(_r2)*_r2.step
    NSING = N
    _r3 = range(1, N + 1)
    for J in _r3:
        if SIGMA_[oSIGMA+J] == ZERO and NSING == N:
            NSING = J - 1
        if NSING < N:
            WA_[oWA+J] = ZERO
    else: J = _r3.start + len(_r3)*_r3.step
    if not NSING < 1:
        for K in range(1, NSING + 1):
            J = NSING - K + 1
            SUM = ZERO
            JP1 = J + 1
            if not NSING < JP1:
                for I in range(JP1, NSING + 1):
                    SUM = SUM + R_[oR+I+J*s1R]*WA_[oWA+I]
            WA_[oWA+J] = (WA_[oWA+J] - SUM)/SIGMA_[oSIGMA+J]
    _r4 = range(1, N + 1)
    for J in _r4:
        L = IPVT_[oIPVT+J]
        X_[oX+L] = WA_[oWA+J]
    else: J = _r4.start + len(_r4)*_r4.step
    return
