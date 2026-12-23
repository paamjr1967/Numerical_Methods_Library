def ssdi(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK):
    """Diagonal Matrix Vector Multiply. Routine to calculate the product  X = DIAG*B, where DIAG is a diagonal matrix."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    I = LOCD = 0
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    LOCD = IWORK_[oIWORK+4] - 1
    for I in range(1, N + 1):
        X_[oX+I] = RWORK_[oRWORK+LOCD + I]*B_[oB+I]
    return
