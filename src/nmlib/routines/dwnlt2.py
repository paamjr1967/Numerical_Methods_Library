def dwnlt2(_ME, _MEND, _IR, _FACTOR, _TAU, _SCALE, _WIC):
    """Subsidiary to WNLIT"""
    DWNLT2 = False
    ME = _ME[0][_ME[1]]
    MEND = _MEND[0][_MEND[1]]
    IR = _IR[0][_IR[1]]
    FACTOR = _FACTOR[0][_FACTOR[1]]
    TAU = _TAU[0][_TAU[1]]
    RN = SN = T = 0.0
    J = 0
    SCALE_, oSCALE_ = _SCALE
    oSCALE = oSCALE_ - 1
    WIC_, oWIC_ = _WIC
    oWIC = oWIC_ - 1
    SN = 0.0
    RN = 0.0
    for J in range(1, MEND + 1):
        T = SCALE_[oSCALE+J]
        if J <= ME:
            T = T/FACTOR
        T = T*WIC_[oWIC+J]**2
        if J < IR:
            SN = SN + T
        else:
            RN = RN + T
    DWNLT2 = RN > SN*(TAU*TAU)
    return DWNLT2
