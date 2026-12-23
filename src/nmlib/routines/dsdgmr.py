from .._rt import _idiv
from .dchkw import dchkw
from .dgmres import dgmres
from .ds2y import ds2y
from .dsdi import dsdi
from .dsds import dsds
from .dsmv import dsmv

def dsdgmr(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _NSAVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _RWORK, _LENW, _IWORK, _LENIW):
    """Diagonally scaled GMRES iterative sparse Ax=b solver. This routine uses the generalized minimum residual (GMRES) method with diagonal scaling to solve possibly non-symmetric linear systems of the form: Ax = b."""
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
    LOCDIN = LOCIGW = LOCIW = LOCRGW = LOCW = MYITOL = 0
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
    ERR_[oERR] = 0.0
    if NSAVE <= 1:
        IERR_[oIERR] = 3
        return
    ds2y(_N, _NELT, _IA, _JA, _A, _ISYM)
    LOCIGW = 11
    LOCIW = LOCIGW + 20
    LOCDIN = 1
    LOCRGW = LOCDIN + N_[oN]
    LOCW = LOCRGW + 1 + N_[oN]*(NSAVE + 6) + NSAVE*(NSAVE + 3)
    IWORK_[oIWORK+4] = LOCDIN
    IWORK_[oIWORK+9] = LOCIW
    IWORK_[oIWORK+10] = LOCW
    dchkw((['DSDGMR'], 0), ([LOCIW], 0), _LENIW, ([LOCW], 0), _LENW, _IERR, _ITER, _ERR)
    if IERR_[oIERR] != 0:
        return
    dsds(_N, _NELT, _IA, _JA, _A, _ISYM, (RWORK_, oRWORK+LOCDIN))
    IWORK_[oIWORK+LOCIGW] = NSAVE
    IWORK_[oIWORK+LOCIGW+1] = NSAVE
    IWORK_[oIWORK+LOCIGW+2] = 0
    IWORK_[oIWORK+LOCIGW+3] = -1
    IWORK_[oIWORK+LOCIGW+4] = _idiv(ITMAX, NSAVE)
    MYITOL = 0
    dgmres(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, dsmv, dsdi, ([MYITOL], 0), _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _RWORK, _RWORK, (RWORK_, oRWORK+LOCRGW), ([LENW - LOCRGW], 0), (IWORK_, oIWORK+LOCIGW), ([20], 0), _RWORK, _IWORK)
    if ITER_[oITER] > ITMAX:
        IERR_[oIERR] = 2
    return
