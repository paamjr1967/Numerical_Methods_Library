def ddres1(_T, _Y, _YPRIME, _DELTA, _IRES, _RPAR, _IPAR):
    """First residual evaluator for DDASQC."""
    T = _T[0][_T[1]]
    IRES = _IRES[0][_IRES[1]]
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
    DELTA_, oDELTA_ = _DELTA
    oDELTA = oDELTA_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    DELTA_[oDELTA+1] = YPRIME_[oYPRIME+1] + 10.0*Y_[oY+1]
    DELTA_[oDELTA+2] = Y_[oY+2] + Y_[oY+1] - 1.0
    return
