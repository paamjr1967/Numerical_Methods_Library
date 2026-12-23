def sdjac1(_T, _Y, _YPRIME, _PD, _CJ, _RPAR, _IPAR):
    """First Jacobian evaluator for SDASQC."""
    T = _T[0][_T[1]]
    CJ = _CJ[0][_CJ[1]]
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
    PD_, oPD_ = _PD
    oPD = oPD_ - 3
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    PD_[oPD+3] = CJ + 10.0
    PD_[oPD+5] = 0.0
    PD_[oPD+4] = 1.0
    PD_[oPD+6] = 1.0
    return
