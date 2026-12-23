from .._rt import sqrt

def dfdeqc(_T, _U, _UPRIME, _RPAR, _IPAR):
    """Derivative evaluator for DDEPAC quick checks."""
    T = _T[0][_T[1]]
    R = RSQ = R3 = 0.0
    U_, oU_ = _U
    oU = oU_ - 1
    UPRIME_, oUPRIME_ = _UPRIME
    oUPRIME = oUPRIME_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    RSQ = U_[oU+1]*U_[oU+1] + U_[oU+2]*U_[oU+2]
    R = sqrt(RSQ)
    R3 = RSQ*R
    UPRIME_[oUPRIME+1] = U_[oU+3]
    UPRIME_[oUPRIME+2] = U_[oU+4]
    UPRIME_[oUPRIME+3] = -(U_[oU+1]/R3)
    UPRIME_[oUPRIME+4] = -(U_[oU+2]/R3)
    return
