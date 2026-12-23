def lde(_RI, _RJ, _LR):
    """Test if two arrays are identical."""
    LDE = False
    LR = _LR[0][_LR[1]]
    I = 0
    RI_, oRI_ = _RI
    oRI = oRI_ - 1
    RJ_, oRJ_ = _RJ
    oRJ = oRJ_ - 1
    LDE = True
    for I in range(1, LR + 1):
        if RI_[oRI+I] != RJ_[oRJ+I]:
            LDE = False
            return LDE
    return LDE
