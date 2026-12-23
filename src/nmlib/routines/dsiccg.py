from .._rt import _idiv, _io, _pad
from .dcg import dcg
from .dchkw import dchkw
from .ds2y import ds2y
from .dsics import dsics
from .dsllti import dsllti
from .dsmv import dsmv
from .xermsg import xermsg

def dsiccg(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _RWORK, _LENW, _IWORK, _LENIW):
    """Incomplete Cholesky Conjugate Gradient Sparse Ax=b Solver. Routine to solve a symmetric positive definite linear system  Ax = b  using the incomplete Cholesky Preconditioned Conjugate Gradient method."""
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
    NL_ = [0]
    LOCDIN = LOCDZ = LOCEL = LOCIEL = LOCIW = LOCJEL = LOCP = LOCR = LOCW = LOCZ = 0
    XERN1 = '        '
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
    if ISYM_[oISYM] == 0:
        NL_[0] = _idiv(NELT_[oNELT] + N_[oN], 2)
    else:
        NL_[0] = NELT_[oNELT]
    LOCJEL = 11
    LOCIEL = LOCJEL + NL_[0]
    LOCIW = LOCIEL + N_[oN] + 1
    LOCEL = 1
    LOCDIN = LOCEL + NL_[0]
    LOCR = LOCDIN + N_[oN]
    LOCZ = LOCR + N_[oN]
    LOCP = LOCZ + N_[oN]
    LOCDZ = LOCP + N_[oN]
    LOCW = LOCDZ + N_[oN]
    dchkw((['DSICCG'], 0), ([LOCIW], 0), _LENIW, ([LOCW], 0), _LENW, _IERR, _ITER, _ERR)
    if IERR_[oIERR] != 0:
        return
    IWORK_[oIWORK+1] = NL_[0]
    IWORK_[oIWORK+2] = LOCJEL
    IWORK_[oIWORK+3] = LOCIEL
    IWORK_[oIWORK+4] = LOCEL
    IWORK_[oIWORK+5] = LOCDIN
    IWORK_[oIWORK+9] = LOCIW
    IWORK_[oIWORK+10] = LOCW
    dsics(_N, _NELT, _IA, _JA, _A, _ISYM, (NL_, 0), (IWORK_, oIWORK+LOCIEL), (IWORK_, oIWORK+LOCJEL), (RWORK_, oRWORK+LOCEL), (RWORK_, oRWORK+LOCDIN), (RWORK_, oRWORK+LOCR), _IERR)
    if IERR_[oIERR] != 0:
        XERN1 = _pad(_io.sformat('(I8)', [IERR_[oIERR]]), 8)
        xermsg((['SLATEC'], 0), (['DSICCG'], 0), (['IC factorization broke down on step ' + XERN1 + '.  Diagonal was set to unity and factorization proceeded.'], 0), ([1], 0), ([1], 0))
        IERR_[oIERR] = 7
    dcg(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, dsmv, dsllti, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, (RWORK_, oRWORK+LOCR), (RWORK_, oRWORK+LOCZ), (RWORK_, oRWORK+LOCP), (RWORK_, oRWORK+LOCDZ), (RWORK_, oRWORK+1), (IWORK_, oIWORK+1))
    return
