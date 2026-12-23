from .issir import issir
from .r1mach import r1mach

def sir(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _DZ, _RWORK, _IWORK):
    """Preconditioned Iterative Refinement Sparse Ax = b Solver. Routine to solve a general linear system  Ax = b  using iterative refinement with a matrix splitting."""
    N_, oN = _N
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    ITOL = _ITOL[0][_ITOL[1]]
    TOL_, oTOL = _TOL
    ITMAX = _ITMAX[0][_ITMAX[1]]
    ITER_, oITER = _ITER
    ERR_, oERR = _ERR
    IERR_, oIERR = _IERR
    IUNIT = _IUNIT[0][_IUNIT[1]]
    BNRM_ = [0.0]
    SOLNRM_ = [0.0]
    TOLMIN = 0.0
    I = K = 0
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
    R_, oR_ = _R
    oR = oR_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    DZ_, oDZ_ = _DZ
    oDZ = oDZ_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    ITER_[oITER] = 0
    IERR_[oIERR] = 0
    if N_[oN] < 1:
        IERR_[oIERR] = 3
        return
    TOLMIN = 500*r1mach(([3], 0))
    if TOL_[oTOL] < TOLMIN:
        TOL_[oTOL] = TOLMIN
        IERR_[oIERR] = 4
    _MATVEC(_N, _X, _R, _NELT, _IA, _JA, _A, _ISYM)
    for I in range(1, N_[oN] + 1):
        R_[oR+I] = B_[oB+I] - R_[oR+I]
    _MSOLVE(_N, _R, _Z, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
    if issir(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _DZ, _RWORK, _IWORK, (BNRM_, 0), (SOLNRM_, 0)) != 0:
        return
    if IERR_[oIERR] != 0:
        return
    for K in range(1, ITMAX + 1):
        ITER_[oITER] = K
        for I in range(1, N_[oN] + 1):
            X_[oX+I] = X_[oX+I] + Z_[oZ+I]
        _MATVEC(_N, _X, _R, _NELT, _IA, _JA, _A, _ISYM)
        for I in range(1, N_[oN] + 1):
            R_[oR+I] = B_[oB+I] - R_[oR+I]
        _MSOLVE(_N, _R, _Z, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
        if issir(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _DZ, _RWORK, _IWORK, (BNRM_, 0), (SOLNRM_, 0)) != 0:
            return
    ITER_[oITER] = ITMAX + 1
    IERR_[oIERR] = 2
    return
