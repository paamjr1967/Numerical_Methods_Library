def mpmlp(_U, _V, _W, _J):
    """Subsidiary to DQDOTA and DQDOTI"""
    W = _W[0][_W[1]]
    J = _J[0][_J[1]]
    I = 0
    U_, oU_ = _U
    oU = oU_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    for I in range(1, J + 1):
        U_[oU+I] = U_[oU+I] + W*V_[oV+I]
    return
