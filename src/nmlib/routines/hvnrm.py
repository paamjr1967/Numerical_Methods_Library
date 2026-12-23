def hvnrm(_V, _NCOMP):
    """Subsidiary to DEABM, DEBDF and DERKF"""
    HVNRM = 0.0
    NCOMP = _NCOMP[0][_NCOMP[1]]
    K = 0
    V_, oV_ = _V
    oV = oV_ - 1
    HVNRM = 0.0
    for K in range(1, NCOMP + 1):
        HVNRM = max(HVNRM, abs(V_[oV+K]))
    return HVNRM
