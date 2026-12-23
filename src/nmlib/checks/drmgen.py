from .._rt import _idiv
from .ismpl import ismpl
from ..routines.rand import rand

def drmgen(_NELTMX, _FACTOR, _IERR, _N, _NELT, _ISYM, _IA, _JA, _A, _F, _SOLN, _DSUM, _ITMP, _IDIAG):
    """This routine generates a 'Random' symmetric or non-symmetric matrix of size N for use in the SLAP Quick Checks."""
    NELTMX = _NELTMX[0][_NELTMX[1]]
    FACTOR = _FACTOR[0][_FACTOR[1]]
    IERR_, oIERR = _IERR
    N = _N[0][_N[1]]
    NELT_, oNELT = _NELT
    ISYM = _ISYM[0][_ISYM[1]]
    DUMMY = 0.0
    I = ICOL = INUM = IROW = K = NL = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    F_, oF_ = _F
    oF = oF_ - 1
    SOLN_, oSOLN_ = _SOLN
    oSOLN = oSOLN_ - 1
    DSUM_, oDSUM_ = _DSUM
    oDSUM = oDSUM_ - 1
    ITMP_, oITMP_ = _ITMP
    oITMP = oITMP_ - 1
    IDIAG_, oIDIAG_ = _IDIAG
    oIDIAG = oIDIAG_ - 1
    DUMMY = 16381.0
    ISEED = int(rand(([DUMMY], 0)))
    IERR_[oIERR] = 0
    for I in range(1, N + 1):
        IDIAG_[oIDIAG+I] = 0
        DSUM_[oDSUM+I] = -1.0
    DUMMY = 0.0
    NELT_[oNELT] = 0
    for ICOL in range(1, N + 1):
        NL = N + 1 - ICOL
        INUM = _idiv(int(rand(([DUMMY], 0))*NL) + 1, 3)
        ismpl(([NL], 0), ([INUM], 0), _ITMP)
        for IROW in range(1, INUM + 1):
            NELT_[oNELT] = NELT_[oNELT] + 1
            if NELT_[oNELT] > NELTMX:
                IERR_[oIERR] = 1
                return
            IA_[oIA+NELT_[oNELT]] = N + 1 - ITMP_[oITMP+IROW]
            JA_[oJA+NELT_[oNELT]] = ICOL
            if IA_[oIA+NELT_[oNELT]] == ICOL:
                IDIAG_[oIDIAG+ICOL] = NELT_[oNELT]
            else:
                A_[oA+NELT_[oNELT]] = -rand(([DUMMY], 0))
                DSUM_[oDSUM+ICOL] = DSUM_[oDSUM+ICOL] + A_[oA+NELT_[oNELT]]
                if ISYM == 0:
                    NELT_[oNELT] = NELT_[oNELT] + 1
                    if NELT_[oNELT] > NELTMX:
                        IERR_[oIERR] = 1
                        return
                    IA_[oIA+NELT_[oNELT]] = ICOL
                    JA_[oJA+NELT_[oNELT]] = IA_[oIA+NELT_[oNELT]-1]
                    A_[oA+NELT_[oNELT]] = A_[oA+NELT_[oNELT]-1]*FACTOR
                    DSUM_[oDSUM+JA_[oJA+NELT_[oNELT]]] = DSUM_[oDSUM+JA_[oJA+NELT_[oNELT]]] + A_[oA+NELT_[oNELT]]
                else:
                    DSUM_[oDSUM+IA_[oIA+NELT_[oNELT]]] = DSUM_[oDSUM+IA_[oIA+NELT_[oNELT]]] + A_[oA+NELT_[oNELT]]
        if IDIAG_[oIDIAG+ICOL] == 0:
            NELT_[oNELT] = NELT_[oNELT] + 1
            if NELT_[oNELT] > NELTMX:
                IERR_[oIERR] = 1
                return
            IDIAG_[oIDIAG+ICOL] = NELT_[oNELT]
            A_[oA+NELT_[oNELT]] = 0.0
            IA_[oIA+NELT_[oNELT]] = ICOL
            JA_[oJA+NELT_[oNELT]] = ICOL
    for I in range(1, N + 1):
        A_[oA+IDIAG_[oIDIAG+I]] = -(1.0001*DSUM_[oDSUM+I])
    for I in range(1, N + 1):
        SOLN_[oSOLN+I] = rand(([DUMMY], 0))
        F_[oF+I] = 0.0
    for K in range(1, NELT_[oNELT] + 1):
        F_[oF+IA_[oIA+K]] = F_[oF+IA_[oIA+K]] + A_[oA+K]*SOLN_[oSOLN+JA_[oJA+K]]
        if ISYM != 0 and IA_[oIA+K] != JA_[oJA+K]:
            F_[oF+JA_[oJA+K]] = F_[oF+JA_[oJA+K]] + A_[oA+K]*SOLN_[oSOLN+IA_[oIA+K]]
    return
