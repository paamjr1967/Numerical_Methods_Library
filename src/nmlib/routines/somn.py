from .._rt import _imod
from .issomn import issomn
from .r1mach import r1mach
from .saxpy import saxpy
from .scopy import scopy
from .sdot import sdot

def somn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MSOLVE, _NSAVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _AP, _EMAP, _DZ, _CSAV, _RWORK, _IWORK):
    """Preconditioned Orthomin Sparse Iterative Ax=b Solver. Routine to solve a general linear system  Ax = b  using the Preconditioned Orthomin method."""
    N_, oN = _N
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    NSAVE = _NSAVE[0][_NSAVE[1]]
    ITOL = _ITOL[0][_ITOL[1]]
    TOL_, oTOL = _TOL
    ITMAX = _ITMAX[0][_ITMAX[1]]
    ITER_, oITER = _ITER
    ERR_, oERR = _ERR
    IERR_, oIERR = _IERR
    IUNIT = _IUNIT[0][_IUNIT[1]]
    BNRM_ = [0.0]
    SOLNRM_ = [0.0]
    AK = AKDEN = AKNUM = BKL = FUZZ = 0.0
    I = IP = IPO = K = L = LMAX = 0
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
    s1P = N_[oN]
    oP = oP_ - 1
    AP_, oAP_ = _AP
    s1AP = N_[oN]
    oAP = oAP_ - 1
    EMAP_, oEMAP_ = _EMAP
    s1EMAP = N_[oN]
    oEMAP = oEMAP_ - 1
    DZ_, oDZ_ = _DZ
    oDZ = oDZ_ - 1
    CSAV_, oCSAV_ = _CSAV
    oCSAV = oCSAV_ - 1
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
    if TOL_[oTOL] < 500*FUZZ:
        TOL_[oTOL] = 500*FUZZ
        IERR_[oIERR] = 4
    FUZZ = FUZZ*FUZZ
    _MATVEC(_N, _X, _R, _NELT, _IA, _JA, _A, _ISYM)
    for I in range(1, N_[oN] + 1):
        R_[oR+I] = B_[oB+I] - R_[oR+I]
    _MSOLVE(_N, _R, _Z, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
    if issomn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _NSAVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _AP, _EMAP, _DZ, _CSAV, _RWORK, _IWORK, ([AK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
        return
    if IERR_[oIERR] != 0:
        return
    for K in range(1, ITMAX + 1):
        ITER_[oITER] = K
        IP = _imod(ITER_[oITER] - 1, NSAVE + 1)
        scopy(_N, _Z, ([1], 0), (P_, oP+IP*s1P+1), ([1], 0))
        _MATVEC(_N, (P_, oP+IP*s1P+1), (AP_, oAP+IP*s1AP+1), _NELT, _IA, _JA, _A, _ISYM)
        _MSOLVE(_N, (AP_, oAP+IP*s1AP+1), (EMAP_, oEMAP+IP*s1EMAP+1), _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
        if NSAVE == 0:
            AKDEN = sdot(_N, _EMAP, ([1], 0), _EMAP, ([1], 0))
        else:
            if ITER_[oITER] > 1:
                LMAX = min(NSAVE, ITER_[oITER] - 1)
                for L in range(1, LMAX + 1):
                    IPO = _imod(IP + (NSAVE + 1 - L), NSAVE + 1)
                    BKL = sdot(_N, (EMAP_, oEMAP+IP*s1EMAP+1), ([1], 0), (EMAP_, oEMAP+IPO*s1EMAP+1), ([1], 0))
                    BKL = BKL*CSAV_[oCSAV+L]
                    saxpy(_N, ([-BKL], 0), (P_, oP+IPO*s1P+1), ([1], 0), (P_, oP+IP*s1P+1), ([1], 0))
                    saxpy(_N, ([-BKL], 0), (AP_, oAP+IPO*s1AP+1), ([1], 0), (AP_, oAP+IP*s1AP+1), ([1], 0))
                    saxpy(_N, ([-BKL], 0), (EMAP_, oEMAP+IPO*s1EMAP+1), ([1], 0), (EMAP_, oEMAP+IP*s1EMAP+1), ([1], 0))
                if NSAVE > 1:
                    for L in range(NSAVE - 1, 0, -1):
                        CSAV_[oCSAV+L+1] = CSAV_[oCSAV+L]
            AKDEN = sdot(_N, (EMAP_, oEMAP+IP*s1EMAP+1), ([1], 0), (EMAP_, oEMAP+IP*s1EMAP+1), ([1], 0))
            if abs(AKDEN) < FUZZ:
                IERR_[oIERR] = 6
                return
            CSAV_[oCSAV+1] = 1.0/AKDEN
        AKNUM = sdot(_N, _Z, ([1], 0), (EMAP_, oEMAP+IP*s1EMAP+1), ([1], 0))
        AK = AKNUM/AKDEN
        saxpy(_N, ([AK], 0), (P_, oP+IP*s1P+1), ([1], 0), _X, ([1], 0))
        saxpy(_N, ([-AK], 0), (AP_, oAP+IP*s1AP+1), ([1], 0), _R, ([1], 0))
        saxpy(_N, ([-AK], 0), (EMAP_, oEMAP+IP*s1EMAP+1), ([1], 0), _Z, ([1], 0))
        if issomn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _NSAVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _AP, _EMAP, _DZ, _CSAV, _RWORK, _IWORK, ([AK], 0), (BNRM_, 0), (SOLNRM_, 0)) != 0:
            return
    ITER_[oITER] = ITMAX + 1
    IERR_[oIERR] = 2
    return
