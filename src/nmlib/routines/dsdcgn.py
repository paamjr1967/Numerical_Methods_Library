from .dcgn import dcgn
from .dchkw import dchkw
from .ds2y import ds2y
from .dsd2s import dsd2s
from .dsdi import dsdi
from .dsmtv import dsmtv
from .dsmv import dsmv

def dsdcgn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _RWORK, _LENW, _IWORK, _LENIW):
    """Diagonally Scaled CG Sparse Ax=b Solver for Normal Eqn's. Routine to solve a general linear system  Ax = b  using diagonal scaling with the Conjugate Gradient method applied to the the normal equations, viz.,  AA'y = b, where  x = A'y."""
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
    LENW = _LENW[0][_LENW[1]]
    LENIW = _LENIW[0][_LENIW[1]]
    LOCATD = LOCATP = LOCATZ = LOCD = LOCDZ = LOCIW = LOCP = LOCR = LOCW = LOCZ = 0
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
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    IERR_[oIERR] = 0
    if N_[oN] < 1 or NELT_[oNELT] < 1:
        IERR_[oIERR] = 3
        return
    ds2y(_N, _NELT, _IA, _JA, _A, _ISYM)
    LOCIW = 11
    LOCD = 1
    LOCR = LOCD + N_[oN]
    LOCZ = LOCR + N_[oN]
    LOCP = LOCZ + N_[oN]
    LOCATP = LOCP + N_[oN]
    LOCATZ = LOCATP + N_[oN]
    LOCDZ = LOCATZ + N_[oN]
    LOCATD = LOCDZ + N_[oN]
    LOCW = LOCATD + N_[oN]
    dchkw((['DSDCGN'], 0), ([LOCIW], 0), _LENIW, ([LOCW], 0), _LENW, _IERR, _ITER, _ERR)
    if IERR_[oIERR] != 0:
        return
    IWORK_[oIWORK+4] = LOCD
    IWORK_[oIWORK+9] = LOCIW
    IWORK_[oIWORK+10] = LOCW
    dsd2s(_N, _NELT, _IA, _JA, _A, _ISYM, (RWORK_, oRWORK+1))
    dcgn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, dsmv, dsmtv, dsdi, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, (RWORK_, oRWORK+LOCR), (RWORK_, oRWORK+LOCZ), (RWORK_, oRWORK+LOCP), (RWORK_, oRWORK+LOCATP), (RWORK_, oRWORK+LOCATZ), (RWORK_, oRWORK+LOCDZ), (RWORK_, oRWORK+LOCATD), _RWORK, _IWORK)
    if ITER_[oITER] > ITMAX:
        IERR_[oIERR] = 2
    return
