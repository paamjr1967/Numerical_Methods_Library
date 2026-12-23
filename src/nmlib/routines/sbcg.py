from .issbcg import issbcg
from .r1mach import r1mach
from .saxpy import saxpy
from .scopy import scopy
from .sdot import sdot

def sbcg(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MTTVEC, _MSOLVE, _MTSOLV, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _RR, _ZZ, _PP, _DZ, _RWORK, _IWORK):
    """Preconditioned BiConjugate Gradient Sparse Ax = b Solver. Routine to solve a Non-Symmetric linear system  Ax = b using the Preconditioned BiConjugate Gradient method."""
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
    AK = AKDEN = BK = BKDEN = BKNUM = FUZZ = TOLMIN = 0.0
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
    P_, oP_ = _P
    oP = oP_ - 1
    RR_, oRR_ = _RR
    oRR = oRR_ - 1
    ZZ_, oZZ_ = _ZZ
    oZZ = oZZ_ - 1
    PP_, oPP_ = _PP
    oPP = oPP_ - 1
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
    FUZZ = r1mach(([3], 0))
    TOLMIN = 500*FUZZ
    FUZZ = FUZZ*FUZZ
    if TOL_[oTOL] < TOLMIN:
        TOL_[oTOL] = TOLMIN
        IERR_[oIERR] = 4
    _MATVEC(_N, _X, _R, _NELT, _IA, _JA, _A, _ISYM)
    for I in range(1, N_[oN] + 1):
        R_[oR+I] = B_[oB+I] - R_[oR+I]
        RR_[oRR+I] = R_[oR+I]
    _MSOLVE(_N, _R, _Z, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
    _MTSOLV(_N, _RR, _ZZ, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
    if issbcg(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _RR, _ZZ, _PP, _DZ, _RWORK, _IWORK, ([AK], 0), ([BK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
        return
    if IERR_[oIERR] != 0:
        return
    for K in range(1, ITMAX + 1):
        ITER_[oITER] = K
        BKNUM = sdot(_N, _Z, ([1], 0), _RR, ([1], 0))
        if abs(BKNUM) <= FUZZ:
            IERR_[oIERR] = 6
            return
        if ITER_[oITER] == 1:
            scopy(_N, _Z, ([1], 0), _P, ([1], 0))
            scopy(_N, _ZZ, ([1], 0), _PP, ([1], 0))
        else:
            BK = BKNUM/BKDEN
            for I in range(1, N_[oN] + 1):
                P_[oP+I] = Z_[oZ+I] + BK*P_[oP+I]
                PP_[oPP+I] = ZZ_[oZZ+I] + BK*PP_[oPP+I]
        BKDEN = BKNUM
        _MATVEC(_N, _P, _Z, _NELT, _IA, _JA, _A, _ISYM)
        AKDEN = sdot(_N, _PP, ([1], 0), _Z, ([1], 0))
        AK = BKNUM/AKDEN
        if abs(AKDEN) <= FUZZ:
            IERR_[oIERR] = 6
            return
        saxpy(_N, ([AK], 0), _P, ([1], 0), _X, ([1], 0))
        saxpy(_N, ([-AK], 0), _Z, ([1], 0), _R, ([1], 0))
        _MTTVEC(_N, _PP, _ZZ, _NELT, _IA, _JA, _A, _ISYM)
        saxpy(_N, ([-AK], 0), _ZZ, ([1], 0), _RR, ([1], 0))
        _MSOLVE(_N, _R, _Z, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
        _MTSOLV(_N, _RR, _ZZ, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
        if issbcg(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _RR, _ZZ, _PP, _DZ, _RWORK, _IWORK, ([AK], 0), ([BK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
            return
    ITER_[oITER] = ITMAX + 1
    IERR_[oIERR] = 2
    return
