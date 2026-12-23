from .d1mach import d1mach
from .daxpy import daxpy
from .ddot import ddot
from .isdcgs import isdcgs

def dcgs(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _R0, _P, _Q, _U, _V1, _V2, _RWORK, _IWORK):
    """Preconditioned BiConjugate Gradient Squared Ax=b Solver. Routine to solve a Non-Symmetric linear system  Ax = b using the Preconditioned BiConjugate Gradient Squared method."""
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
    AK = AKM = BK = FUZZ = RHON = RHONM1 = SIGMA = TOLMIN = 0.0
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
    R0_, oR0_ = _R0
    oR0 = oR0_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    U_, oU_ = _U
    oU = oU_ - 1
    V1_, oV1_ = _V1
    oV1 = oV1_ - 1
    V2_, oV2_ = _V2
    oV2 = oV2_ - 1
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
        V1_[oV1+I] = R_[oR+I] - B_[oB+I]
    _MSOLVE(_N, _V1, _R, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
    if isdcgs(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _R0, _P, _Q, _U, _V1, _V2, _RWORK, _IWORK, ([AK], 0), ([BK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
        return
    if IERR_[oIERR] != 0:
        return
    FUZZ = d1mach(([3], 0))**2
    for I in range(1, N_[oN] + 1):
        R0_[oR0+I] = R_[oR+I]
    RHONM1 = 1.0
    for K in range(1, ITMAX + 1):
        ITER_[oITER] = K
        RHON = ddot(_N, _R0, ([1], 0), _R, ([1], 0))
        if abs(RHONM1) < FUZZ:
            IERR_[oIERR] = 5
            return
        BK = RHON/RHONM1
        if ITER_[oITER] == 1:
            for I in range(1, N_[oN] + 1):
                U_[oU+I] = R_[oR+I]
                P_[oP+I] = R_[oR+I]
        else:
            for I in range(1, N_[oN] + 1):
                U_[oU+I] = R_[oR+I] + BK*Q_[oQ+I]
                V1_[oV1+I] = Q_[oQ+I] + BK*P_[oP+I]
            for I in range(1, N_[oN] + 1):
                P_[oP+I] = U_[oU+I] + BK*V1_[oV1+I]
        _MATVEC(_N, _P, _V2, _NELT, _IA, _JA, _A, _ISYM)
        _MSOLVE(_N, _V2, _V1, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
        SIGMA = ddot(_N, _R0, ([1], 0), _V1, ([1], 0))
        if abs(SIGMA) < FUZZ:
            IERR_[oIERR] = 6
            return
        AK = RHON/SIGMA
        AKM = -AK
        for I in range(1, N_[oN] + 1):
            Q_[oQ+I] = U_[oU+I] + AKM*V1_[oV1+I]
        for I in range(1, N_[oN] + 1):
            V1_[oV1+I] = U_[oU+I] + Q_[oQ+I]
        daxpy(_N, ([AKM], 0), _V1, ([1], 0), _X, ([1], 0))
        _MATVEC(_N, _V1, _V2, _NELT, _IA, _JA, _A, _ISYM)
        _MSOLVE(_N, _V2, _V1, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
        daxpy(_N, ([AKM], 0), _V1, ([1], 0), _R, ([1], 0))
        if isdcgs(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _R0, _P, _Q, _U, _V1, _V2, _RWORK, _IWORK, ([AK], 0), ([BK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
            return
        RHONM1 = RHON
    ITER_[oITER] = ITMAX + 1
    IERR_[oIERR] = 2
    return
