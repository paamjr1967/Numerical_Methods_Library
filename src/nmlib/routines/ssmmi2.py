def ssmmi2(_N, _B, _X, _IL, _JL, _L, _DINV, _IU, _JU, _U):
    """SLAP Backsolve for LDU Factorization of Normal Equations. To solve a system of the form  (L*D*U)*(L*D*U)' X = B, where L is a unit lower triangular matrix, D is a diagonal matrix, and U is a unit upper triangular matrix and ' denotes transpose."""
    N = _N[0][_N[1]]
    I = ICOL = IROW = J = JBGN = JEND = 0
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IL_, oIL_ = _IL
    oIL = oIL_ - 1
    JL_, oJL_ = _JL
    oJL = oJL_ - 1
    L_, oL_ = _L
    oL = oL_ - 1
    DINV_, oDINV_ = _DINV
    oDINV = oDINV_ - 1
    IU_, oIU_ = _IU
    oIU = oIU_ - 1
    JU_, oJU_ = _JU
    oJU = oJU_ - 1
    U_, oU_ = _U
    oU = oU_ - 1
    for I in range(1, N + 1):
        X_[oX+I] = B_[oB+I]
    for IROW in range(2, N + 1):
        JBGN = IL_[oIL+IROW]
        JEND = IL_[oIL+IROW+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                X_[oX+IROW] = X_[oX+IROW] - L_[oL+J]*X_[oX+JL_[oJL+J]]
    for I in range(1, N + 1):
        X_[oX+I] = X_[oX+I]*DINV_[oDINV+I]
    for ICOL in range(N, 1, -1):
        JBGN = JU_[oJU+ICOL]
        JEND = JU_[oJU+ICOL+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                X_[oX+IU_[oIU+J]] = X_[oX+IU_[oIU+J]] - U_[oU+J]*X_[oX+ICOL]
    for IROW in range(2, N + 1):
        JBGN = JU_[oJU+IROW]
        JEND = JU_[oJU+IROW+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                X_[oX+IROW] = X_[oX+IROW] - U_[oU+J]*X_[oX+IU_[oIU+J]]
    for I in range(1, N + 1):
        X_[oX+I] = X_[oX+I]*DINV_[oDINV+I]
    for ICOL in range(N, 1, -1):
        JBGN = IL_[oIL+ICOL]
        JEND = IL_[oIL+ICOL+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                X_[oX+JL_[oJL+J]] = X_[oX+JL_[oJL+J]] - L_[oL+J]*X_[oX+ICOL]
    return
