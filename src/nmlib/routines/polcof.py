def polcof(_XX, _N, _X, _C, _D, _WORK):
    """Compute the coefficients of the polynomial fit (including Hermite polynomial fits) produced by a previous call to POLINT."""
    XX = _XX[0][_XX[1]]
    N = _N[0][_N[1]]
    K = NM1 = KM1 = NPKM1 = KM2N = NMKP1 = I = KM2NPI = IM1 = KM1PI = 0
    PONE = PTWO = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    for K in range(1, N + 1):
        D_[oD+K] = C_[oC+K]
    if N == 1:
        return
    WORK_[oWORK+1] = 1.0
    PONE = C_[oC+1]
    NM1 = N - 1
    for K in range(2, N + 1):
        KM1 = K - 1
        NPKM1 = N + K - 1
        WORK_[oWORK+NPKM1] = XX - X_[oX+KM1]
        WORK_[oWORK+K] = WORK_[oWORK+NPKM1]*WORK_[oWORK+KM1]
        PTWO = PONE + WORK_[oWORK+K]*C_[oC+K]
        PONE = PTWO
    D_[oD+1] = PTWO
    if N == 2:
        return
    for K in range(2, NM1 + 1):
        KM1 = K - 1
        KM2N = K - 2 + N
        NMKP1 = N - K + 1
        for I in range(2, NMKP1 + 1):
            KM2NPI = KM2N + I
            IM1 = I - 1
            KM1PI = KM1 + I
            WORK_[oWORK+I] = WORK_[oWORK+KM2NPI]*WORK_[oWORK+IM1] + WORK_[oWORK+I]
            D_[oD+K] = D_[oD+K] + WORK_[oWORK+I]*D_[oD+KM1PI]
    return
