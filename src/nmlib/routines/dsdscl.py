from .._rt import _common, sqrt

C_DSLBLK = _common('DSLBLK', 1)

def dsdscl(_N, _NELT, _IA, _JA, _A, _ISYM, _X, _B, _DINV, _JOB, _ITOL):
    """Diagonal Scaling of system Ax = b. This routine scales (and unscales) the system  Ax = b by symmetric diagonal scaling."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    JOB = _JOB[0][_JOB[1]]
    ITOL = _ITOL[0][_ITOL[1]]
    DI = 0.0
    ICOL = J = JBGN = JEND = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    DINV_, oDINV_ = _DINV
    oDINV = oDINV_ - 1
    if JOB != 0:
        for ICOL in range(1, N + 1):
            DINV_[oDINV+ICOL] = 1.0/sqrt(A_[oA+JA_[oJA+ICOL]])
    else:
        for ICOL in range(1, N + 1):
            DINV_[oDINV+ICOL] = 1.0/DINV_[oDINV+ICOL]
    for ICOL in range(1, N + 1):
        JBGN = JA_[oJA+ICOL]
        JEND = JA_[oJA+ICOL+1] - 1
        DI = DINV_[oDINV+ICOL]
        for J in range(JBGN, JEND + 1):
            A_[oA+J] = DINV_[oDINV+IA_[oIA+J]]*A_[oA+J]*DI
    for ICOL in range(1, N + 1):
        B_[oB+ICOL] = B_[oB+ICOL]*DINV_[oDINV+ICOL]
        X_[oX+ICOL] = X_[oX+ICOL]/DINV_[oDINV+ICOL]
    if ITOL == 11:
        for ICOL in range(1, N + 1):
            C_DSLBLK[ICOL-1] = C_DSLBLK[ICOL-1]/DINV_[oDINV+ICOL]
    return
