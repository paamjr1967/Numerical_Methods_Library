def dhvnrm(_V, _NCOMP):
    """Subsidiary to DDEABM, DDEBDF and DDERKF"""
    DHVNRM = 0.0
    NCOMP = _NCOMP[0][_NCOMP[1]]
    K = 0
    V_, oV_ = _V
    oV = oV_ - 1
    DHVNRM = 0.0
    for K in range(1, NCOMP + 1):
        DHVNRM = max(DHVNRM, abs(V_[oV+K]))
    return DHVNRM
