from .._rt import _drange

ML = 5
MU = 0
NEQ = 25
NG = 5
ALPH1 = 1.0
ALPH2 = 1.0

def sdjac2(_T, _Y, _YPRIME, _PD, _CJ, _RPAR, _IPAR):
    """Second Jacobian evaluator for SDASQC."""
    T = _T[0][_T[1]]
    CJ = _CJ[0][_CJ[1]]
    J = MBAND = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
    PD_, oPD_ = _PD
    oPD = oPD_ - 12
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    MBAND = ML + MU + 1
    for J in range(1, NEQ + 1):
        PD_[oPD+MBAND+J*11] = -2.0 - CJ
        PD_[oPD+MBAND+J*11+1] = ALPH1
        PD_[oPD+MBAND+J*11+2] = 0.0
        PD_[oPD+MBAND+J*11+3] = 0.0
        PD_[oPD+MBAND+J*11+4] = 0.0
        PD_[oPD+MBAND+J*11+5] = ALPH2
    for J in _drange(1, NEQ, NG):
        PD_[oPD+MBAND+J*11+1] = 0.0
    return
