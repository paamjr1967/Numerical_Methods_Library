from .._rt import sqrt

def djac(_T, _U, _PD, _NROWPD, _RPAR, _IPAR):
    """Evaluate Jacobian for DDEBDF quick check."""
    T = _T[0][_T[1]]
    NROWPD = _NROWPD[0][_NROWPD[1]]
    R = R5 = RSQ = U1SQ = U2SQ = U1U2 = 0.0
    U_, oU_ = _U
    oU = oU_ - 1
    PD_, oPD_ = _PD
    s1PD = NROWPD
    oPD = oPD_ - s1PD - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    U1SQ = U_[oU+1]*U_[oU+1]
    U2SQ = U_[oU+2]*U_[oU+2]
    U1U2 = U_[oU+1]*U_[oU+2]
    RSQ = U1SQ + U2SQ
    R = sqrt(RSQ)
    R5 = RSQ*RSQ*R
    PD_[oPD+s1PD+3] = (3.0*U1SQ - RSQ)/R5
    PD_[oPD+s1PD+4] = 3.0*U1U2/R5
    PD_[oPD+2*s1PD+3] = PD_[oPD+s1PD+4]
    PD_[oPD+2*s1PD+4] = (3.0*U2SQ - RSQ)/R5
    PD_[oPD+3*s1PD+1] = 1.0
    PD_[oPD+4*s1PD+2] = 1.0
    return
