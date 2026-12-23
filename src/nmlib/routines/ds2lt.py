def ds2lt(_N, _NELT, _IA, _JA, _A, _ISYM, _NEL, _IEL, _JEL, _EL):
    """Lower Triangle Preconditioner SLAP Set Up. Routine to store the lower triangle of a matrix stored in the SLAP Column format."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    NEL_, oNEL = _NEL
    I = ICOL = J = JBGN = JEND = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    IEL_, oIEL_ = _IEL
    oIEL = oIEL_ - 1
    JEL_, oJEL_ = _JEL
    oJEL = oJEL_ - 1
    EL_, oEL_ = _EL
    oEL = oEL_ - 1
    if ISYM == 0:
        NEL_[oNEL] = 0
        for ICOL in range(1, N + 1):
            JEL_[oJEL+ICOL] = NEL_[oNEL] + 1
            JBGN = JA_[oJA+ICOL]
            JEND = JA_[oJA+ICOL+1] - 1
            for J in range(JBGN, JEND + 1):
                if IA_[oIA+J] >= ICOL:
                    NEL_[oNEL] = NEL_[oNEL] + 1
                    IEL_[oIEL+NEL_[oNEL]] = IA_[oIA+J]
                    EL_[oEL+NEL_[oNEL]] = A_[oA+J]
        JEL_[oJEL+N+1] = NEL_[oNEL] + 1
    else:
        NEL_[oNEL] = NELT
        for I in range(1, NELT + 1):
            IEL_[oIEL+I] = IA_[oIA+I]
            EL_[oEL+I] = A_[oA+I]
        for I in range(1, N + 1 + 1):
            JEL_[oJEL+I] = JA_[oJA+I]
    return
