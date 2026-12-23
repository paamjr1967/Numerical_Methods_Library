def sdatrp(_X, _XOUT, _YOUT, _YPOUT, _NEQ, _KOLD, _PHI, _PSI):
    """Interpolation routine for SDASSL."""
    X = _X[0][_X[1]]
    XOUT = _XOUT[0][_XOUT[1]]
    NEQ = _NEQ[0][_NEQ[1]]
    KOLD = _KOLD[0][_KOLD[1]]
    I = J = KOLDP1 = 0
    C = D = GAMMA = TEMP1 = 0.0
    YOUT_, oYOUT_ = _YOUT
    oYOUT = oYOUT_ - 1
    YPOUT_, oYPOUT_ = _YPOUT
    oYPOUT = oYPOUT_ - 1
    PHI_, oPHI_ = _PHI
    s1PHI = NEQ
    oPHI = oPHI_ - s1PHI - 1
    PSI_, oPSI_ = _PSI
    oPSI = oPSI_ - 1
    KOLDP1 = KOLD + 1
    TEMP1 = XOUT - X
    for I in range(1, NEQ + 1):
        YOUT_[oYOUT+I] = PHI_[oPHI+I+s1PHI]
        YPOUT_[oYPOUT+I] = 0.0
    C = 1.0
    D = 0.0
    GAMMA = TEMP1/PSI_[oPSI+1]
    for J in range(2, KOLDP1 + 1):
        D = D*GAMMA + C/PSI_[oPSI+J-1]
        C = C*GAMMA
        GAMMA = (TEMP1 + PSI_[oPSI+J-1])/PSI_[oPSI+J]
        for I in range(1, NEQ + 1):
            YOUT_[oYOUT+I] = YOUT_[oYOUT+I] + C*PHI_[oPHI+I+J*s1PHI]
            YPOUT_[oYPOUT+I] = YPOUT_[oYPOUT+I] + D*PHI_[oPHI+I+J*s1PHI]
    return
