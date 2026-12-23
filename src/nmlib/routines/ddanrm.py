from .._rt import sqrt

def ddanrm(_NEQ, _V, _WT, _RPAR, _IPAR):
    """Compute vector norm for DDASSL."""
    DDANRM = 0.0
    NEQ = _NEQ[0][_NEQ[1]]
    I = 0
    SUM = VMAX = 0.0
    V_, oV_ = _V
    oV = oV_ - 1
    WT_, oWT_ = _WT
    oWT = oWT_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    DDANRM = 0.0
    VMAX = 0.0
    for I in range(1, NEQ + 1):
        if abs(V_[oV+I]/WT_[oWT+I]) > VMAX:
            VMAX = abs(V_[oV+I]/WT_[oWT+I])
    if VMAX <= 0.0:
        return DDANRM
    SUM = 0.0
    for I in range(1, NEQ + 1):
        SUM = SUM + (V_[oV+I]/WT_[oWT+I]/VMAX)**2
    DDANRM = VMAX*sqrt(SUM/NEQ)
    return DDANRM
