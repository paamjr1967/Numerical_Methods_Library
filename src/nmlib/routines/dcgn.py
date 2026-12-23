from .d1mach import d1mach
from .daxpy import daxpy
from .dcopy import dcopy
from .ddot import ddot
from .isdcgn import isdcgn

def dcgn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MTTVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _ATP, _ATZ, _DZ, _ATDZ, _RWORK, _IWORK):
    """Preconditioned CG Sparse Ax=b Solver for Normal Equations. Routine to solve a general linear system  Ax = b  using the Preconditioned Conjugate Gradient method applied to the normal equations  AA'y = b, x=A'y."""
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
    AK = AKDEN = BK = BKDEN = BKNUM = TOLMIN = 0.0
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
    ATP_, oATP_ = _ATP
    oATP = oATP_ - 1
    ATZ_, oATZ_ = _ATZ
    oATZ = oATZ_ - 1
    DZ_, oDZ_ = _DZ
    oDZ = oDZ_ - 1
    ATDZ_, oATDZ_ = _ATDZ
    oATDZ = oATDZ_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    ITER_[oITER] = 0
    IERR_[oIERR] = 0
    if N_[oN] < 1:
        IERR_[oIERR] = 3
        return
    TOLMIN = 500*d1mach(([3], 0))
    if TOL_[oTOL] < TOLMIN:
        TOL_[oTOL] = TOLMIN
        IERR_[oIERR] = 4
    _MATVEC(_N, _X, _R, _NELT, _IA, _JA, _A, _ISYM)
    for I in range(1, N_[oN] + 1):
        R_[oR+I] = B_[oB+I] - R_[oR+I]
    _MSOLVE(_N, _R, _Z, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
    _MTTVEC(_N, _Z, _ATZ, _NELT, _IA, _JA, _A, _ISYM)
    if isdcgn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MTTVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _ATP, _ATZ, _DZ, _ATDZ, _RWORK, _IWORK, ([AK], 0), ([BK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
        return
    if IERR_[oIERR] != 0:
        return
    for K in range(1, ITMAX + 1):
        ITER_[oITER] = K
        BKNUM = ddot(_N, _Z, ([1], 0), _R, ([1], 0))
        if BKNUM <= 0.0:
            IERR_[oIERR] = 6
            return
        if ITER_[oITER] == 1:
            dcopy(_N, _Z, ([1], 0), _P, ([1], 0))
        else:
            BK = BKNUM/BKDEN
            for I in range(1, N_[oN] + 1):
                P_[oP+I] = Z_[oZ+I] + BK*P_[oP+I]
        BKDEN = BKNUM
        if ITER_[oITER] != 1:
            daxpy(_N, ([BK], 0), _ATP, ([1], 0), _ATZ, ([1], 0))
        dcopy(_N, _ATZ, ([1], 0), _ATP, ([1], 0))
        AKDEN = ddot(_N, _ATP, ([1], 0), _ATP, ([1], 0))
        if AKDEN <= 0.0:
            IERR_[oIERR] = 6
            return
        AK = BKNUM/AKDEN
        daxpy(_N, ([AK], 0), _ATP, ([1], 0), _X, ([1], 0))
        _MATVEC(_N, _ATP, _Z, _NELT, _IA, _JA, _A, _ISYM)
        daxpy(_N, ([-AK], 0), _Z, ([1], 0), _R, ([1], 0))
        _MSOLVE(_N, _R, _Z, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
        _MTTVEC(_N, _Z, _ATZ, _NELT, _IA, _JA, _A, _ISYM)
        if isdcgn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MTTVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _ATP, _ATZ, _DZ, _ATDZ, _RWORK, _IWORK, ([AK], 0), ([BK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
            return
    ITER_[oITER] = ITMAX + 1
    return
