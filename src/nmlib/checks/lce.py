def lce(_RI, _RJ, _LR):
    """Test if two arrays are identical."""
    LCE = False
    LR = _LR[0][_LR[1]]
    I = 0
    RI_, oRI_ = _RI
    oRI = oRI_ - 1
    RJ_, oRJ_ = _RJ
    oRJ = oRJ_ - 1
    LCE = True
    for I in range(1, LR + 1):
        if RI_[oRI+I] != RJ_[oRJ+I]:
            LCE = False
            return LCE
    return LCE
