def dllti2(_N, _B, _X, _NEL, _IEL, _JEL, _EL, _DINV):
    """SLAP Backsolve routine for LDL' Factorization. Routine to solve a system of the form  L*D*L' X = B, where L is a unit lower triangular matrix and D is a diagonal matrix and ' means transpose."""
    N = _N[0][_N[1]]
    NEL = _NEL[0][_NEL[1]]
    I = IBGN = IEND = IROW = 0
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IEL_, oIEL_ = _IEL
    oIEL = oIEL_ - 1
    JEL_, oJEL_ = _JEL
    oJEL = oJEL_ - 1
    EL_, oEL_ = _EL
    oEL = oEL_ - 1
    DINV_, oDINV_ = _DINV
    oDINV = oDINV_ - 1
    for I in range(1, N + 1):
        X_[oX+I] = B_[oB+I]
    for IROW in range(1, N + 1):
        IBGN = IEL_[oIEL+IROW] + 1
        IEND = IEL_[oIEL+IROW+1] - 1
        if IBGN <= IEND:
            for I in range(IBGN, IEND + 1):
                X_[oX+IROW] = X_[oX+IROW] - EL_[oEL+I]*X_[oX+JEL_[oJEL+I]]
    for I in range(1, N + 1):
        X_[oX+I] = X_[oX+I]*DINV_[oDINV+I]
    for IROW in range(N, 1, -1):
        IBGN = IEL_[oIEL+IROW] + 1
        IEND = IEL_[oIEL+IROW+1] - 1
        if IBGN <= IEND:
            for I in range(IBGN, IEND + 1):
                X_[oX+JEL_[oJEL+I]] = X_[oX+JEL_[oJEL+I]] - EL_[oEL+I]*X_[oX+IROW]
    return
