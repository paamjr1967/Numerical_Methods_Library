def dsmtv(_N, _X, _Y, _NELT, _IA, _JA, _A, _ISYM):
    """SLAP Column Format Sparse Matrix Transpose Vector Product. Routine to calculate the sparse matrix vector product: Y = A'*X, where ' denotes transpose."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    I = IBGN = ICOL = IEND = IROW = J = JBGN = JEND = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    for I in range(1, N + 1):
        Y_[oY+I] = 0.0
    for IROW in range(1, N + 1):
        IBGN = JA_[oJA+IROW]
        IEND = JA_[oJA+IROW+1] - 1
        for I in range(IBGN, IEND + 1):
            Y_[oY+IROW] = Y_[oY+IROW] + A_[oA+I]*X_[oX+IA_[oIA+I]]
    if ISYM == 1:
        for ICOL in range(1, N + 1):
            JBGN = JA_[oJA+ICOL] + 1
            JEND = JA_[oJA+ICOL+1] - 1
            if not JBGN > JEND:
                for J in range(JBGN, JEND + 1):
                    Y_[oY+IA_[oIA+J]] = Y_[oY+IA_[oIA+J]] + A_[oA+J]*X_[oX+ICOL]
    return
