NG = 5
ALPH1 = 1.0
ALPH2 = 1.0

def sdres2(_T, _Y, _YPRIME, _DELTA, _IRES, _RPAR, _IPAR):
    """Second residual evaluator for SDASQC."""
    T = _T[0][_T[1]]
    IRES = _IRES[0][_IRES[1]]
    I = J = K = 0
    D = 0.0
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
    for J in range(1, NG + 1):
        for I in range(1, NG + 1):
            K = I + (J - 1)*NG
            D = -(2.0*Y_[oY+K])
            if I != 1:
                D = D + Y_[oY+K-1]*ALPH1
            if J != 1:
                D = D + Y_[oY+K - NG]*ALPH2
            DELTA_[oDELTA+K] = D - YPRIME_[oYPRIME+K]
    return
