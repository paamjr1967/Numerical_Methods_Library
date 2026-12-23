from .schkw import schkw
from .somn import somn
from .ss2y import ss2y
from .ssdi import ssdi
from .ssds import ssds
from .ssmv import ssmv

def ssdomn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _NSAVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _RWORK, _LENW, _IWORK, _LENIW):
    """Diagonally Scaled Orthomin Sparse Iterative Ax=b Solver. Routine to solve a general linear system  Ax = b  using the Orthomin method with diagonal scaling."""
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
    LENW = _LENW[0][_LENW[1]]
    LENIW = _LENIW[0][_LENIW[1]]
    LOCAP = LOCCSA = LOCDIN = LOCDZ = LOCEMA = LOCIW = LOCP = LOCR = LOCW = LOCZ = 0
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
    LOCZ = LOCR + N_[oN]
    LOCP = LOCZ + N_[oN]
    LOCAP = LOCP + N_[oN]*(NSAVE + 1)
    LOCEMA = LOCAP + N_[oN]*(NSAVE + 1)
    LOCDZ = LOCEMA + N_[oN]*(NSAVE + 1)
    LOCCSA = LOCDZ + N_[oN]
    LOCW = LOCCSA + NSAVE
    schkw((['SSDOMN'], 0), ([LOCIW], 0), _LENIW, ([LOCW], 0), _LENW, _IERR, _ITER, _ERR)
    if IERR_[oIERR] != 0:
        return
    IWORK_[oIWORK+4] = LOCDIN
    IWORK_[oIWORK+9] = LOCIW
    IWORK_[oIWORK+10] = LOCW
    ssds(_N, _NELT, _IA, _JA, _A, _ISYM, (RWORK_, oRWORK+LOCDIN))
    somn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, ssmv, ssdi, _NSAVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, (RWORK_, oRWORK+LOCR), (RWORK_, oRWORK+LOCZ), (RWORK_, oRWORK+LOCP), (RWORK_, oRWORK+LOCAP), (RWORK_, oRWORK+LOCEMA), (RWORK_, oRWORK+LOCDZ), (RWORK_, oRWORK+LOCCSA), _RWORK, _IWORK)
    return
