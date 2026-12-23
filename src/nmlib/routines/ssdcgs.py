from .scgs import scgs
from .schkw import schkw
from .ss2y import ss2y
from .ssdi import ssdi
from .ssds import ssds
from .ssmv import ssmv

def ssdcgs(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _RWORK, _LENW, _IWORK, _LENIW):
    """Diagonally Scaled CGS Sparse Ax=b Solver. Routine to solve a linear system  Ax = b  using the BiConjugate Gradient Squared method with diagonal scaling."""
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
    LOCDIN = LOCIW = LOCP = LOCQ = LOCR = LOCR0 = LOCU = LOCV1 = LOCV2 = LOCW = 0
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
    ss2y(_N, _NELT, _IA, _JA, _A, _ISYM)
    LOCIW = 11
    LOCDIN = 1
    LOCR = LOCDIN + N_[oN]
    LOCR0 = LOCR + N_[oN]
    LOCP = LOCR0 + N_[oN]
    LOCQ = LOCP + N_[oN]
    LOCU = LOCQ + N_[oN]
    LOCV1 = LOCU + N_[oN]
    LOCV2 = LOCV1 + N_[oN]
    LOCW = LOCV2 + N_[oN]
    schkw((['SSDCGS'], 0), ([LOCIW], 0), _LENIW, ([LOCW], 0), _LENW, _IERR, _ITER, _ERR)
    if IERR_[oIERR] != 0:
        return
    IWORK_[oIWORK+4] = LOCDIN
    IWORK_[oIWORK+9] = LOCIW
    IWORK_[oIWORK+10] = LOCW
    ssds(_N, _NELT, _IA, _JA, _A, _ISYM, (RWORK_, oRWORK+LOCDIN))
    scgs(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, ssmv, ssdi, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, (RWORK_, oRWORK+LOCR), (RWORK_, oRWORK+LOCR0), (RWORK_, oRWORK+LOCP), (RWORK_, oRWORK+LOCQ), (RWORK_, oRWORK+LOCU), (RWORK_, oRWORK+LOCV1), (RWORK_, oRWORK+LOCV2), (RWORK_, oRWORK+1), (IWORK_, oIWORK+1))
    return
