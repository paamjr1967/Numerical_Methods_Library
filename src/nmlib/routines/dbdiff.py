def dbdiff(_L, _V):
    """Subsidiary to DBSKIN"""
    L = _L[0][_L[1]]
    J = K = 0
    V_, oV_ = _V
    oV = oV_ - 1
    if L == 1:
        return
    for J in range(2, L + 1):
        K = L
        for I in range(J, L + 1):
            V_[oV+K] = V_[oV+K-1] - V_[oV+K]
            K = K - 1
    return
