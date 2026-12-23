def sdawts(_NEQ, _IWT, _RTOL, _ATOL, _Y, _WT, _RPAR, _IPAR):
    """Set error weight vector for SDASSL."""
    NEQ = _NEQ[0][_NEQ[1]]
    IWT = _IWT[0][_IWT[1]]
    I = 0
    ATOLI = RTOLI = 0.0
    RTOL_, oRTOL_ = _RTOL
    oRTOL = oRTOL_ - 1
    ATOL_, oATOL_ = _ATOL
    oATOL = oATOL_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    WT_, oWT_ = _WT
    oWT = oWT_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    RTOLI = RTOL_[oRTOL+1]
    ATOLI = ATOL_[oATOL+1]
    for I in range(1, NEQ + 1):
        if IWT != 0:
            RTOLI = RTOL_[oRTOL+I]
            ATOLI = ATOL_[oATOL+I]
        WT_[oWT+I] = RTOLI*abs(Y_[oY+I]) + ATOLI
    return
