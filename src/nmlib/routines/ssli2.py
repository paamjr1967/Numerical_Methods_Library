def ssli2(_N, _B, _X, _NEL, _IEL, _JEL, _EL):
    """SLAP Lower Triangle Matrix Backsolve. Routine to solve a system of the form  Lx = b , where L is a lower triangular matrix."""
    N = _N[0][_N[1]]
    NEL = _NEL[0][_NEL[1]]
    I = ICOL = J = JBGN = JEND = 0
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
    for I in range(1, N + 1):
        X_[oX+I] = B_[oB+I]
    for ICOL in range(1, N + 1):
        X_[oX+ICOL] = X_[oX+ICOL]/EL_[oEL+JEL_[oJEL+ICOL]]
        JBGN = JEL_[oJEL+ICOL] + 1
        JEND = JEL_[oJEL+ICOL+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                X_[oX+IEL_[oIEL+J]] = X_[oX+IEL_[oIEL+J]] - EL_[oEL+J]*X_[oX+ICOL]
    return
