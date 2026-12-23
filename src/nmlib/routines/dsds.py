def dsds(_N, _NELT, _IA, _JA, _A, _ISYM, _DINV):
    """Diagonal Scaling Preconditioner SLAP Set Up. Routine to compute the inverse of the diagonal of a matrix stored in the SLAP Column format."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    ICOL = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    DINV_, oDINV_ = _DINV
    oDINV = oDINV_ - 1
    for ICOL in range(1, N + 1):
        DINV_[oDINV+ICOL] = 1.0/A_[oA+JA_[oJA+ICOL]]
    return
