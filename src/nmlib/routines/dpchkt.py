def dpchkt(_N, _X, _KNOTYP, _T):
    """Compute B-spline knot sequence for DPCHBS."""
    N = _N[0][_N[1]]
    KNOTYP = _KNOTYP[0][_KNOTYP[1]]
    J = K = NDIM = 0
    HBEG = HEND = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    T_, oT_ = _T
    oT = oT_ - 1
    NDIM = 2*N
    J = 1
    for K in range(1, N + 1):
        J = J + 2
        T_[oT+J] = X_[oX+K]
        T_[oT+J+1] = T_[oT+J]
    HBEG = X_[oX+2] - X_[oX+1]
    HEND = X_[oX+N] - X_[oX+N-1]
    if KNOTYP == 1:
        T_[oT+2] = X_[oX+1] - HBEG
        T_[oT+NDIM+3] = X_[oX+N] + HEND
    elif KNOTYP == 2:
        T_[oT+2] = X_[oX+1] - HEND
        T_[oT+NDIM+3] = X_[oX+N] + HBEG
    else:
        T_[oT+2] = X_[oX+1]
        T_[oT+NDIM+3] = X_[oX+N]
    T_[oT+1] = T_[oT+2]
    T_[oT+NDIM+4] = T_[oT+NDIM+3]
    return
