def ssd2s(_N, _NELT, _IA, _JA, _A, _ISYM, _DINV):
    """Diagonal Scaling Preconditioner SLAP Normal Eqns Set Up. Routine to compute the inverse of the diagonal of the matrix A*A', where A is stored in SLAP-Column format."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    I = K = KBGN = KEND = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    DINV_, oDINV_ = _DINV
    oDINV = oDINV_ - 1
    for I in range(1, N + 1):
        DINV_[oDINV+I] = 0.0
    for I in range(1, N + 1):
        KBGN = JA_[oJA+I]
        KEND = JA_[oJA+I+1] - 1
        for K in range(KBGN, KEND + 1):
            DINV_[oDINV+IA_[oIA+K]] = DINV_[oDINV+IA_[oIA+K]] + A_[oA+K]**2
        if ISYM == 1:
            KBGN = KBGN + 1
            if KBGN <= KEND:
                for K in range(KBGN, KEND + 1):
                    DINV_[oDINV+I] = DINV_[oDINV+I] + A_[oA+K]**2
    for I in range(1, N + 1):
        DINV_[oDINV+I] = 1.0/DINV_[oDINV+I]
    return
