from .dbcg import dbcg
from .dchkw import dchkw
from .ds2y import ds2y
from .dsilus import dsilus
from .dslui import dslui
from .dsluti import dsluti
from .dsmtv import dsmtv
from .dsmv import dsmv

def dslubc(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _RWORK, _LENW, _IWORK, _LENIW):
    """Incomplete LU BiConjugate Gradient Sparse Ax=b Solver. Routine to solve a linear system  Ax = b  using the BiConjugate Gradient method with Incomplete LU decomposition preconditioning."""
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
    ICOL = J = JBGN = JEND = LOCDIN = LOCDZ = LOCIL = LOCIU = LOCIW = LOCJL = LOCJU = LOCL = 0
    LOCNC = LOCNR = LOCP = LOCPP = LOCR = LOCRR = LOCU = LOCW = LOCZ = LOCZZ = NL = NU = 0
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
    NL = 0
    NU = 0
    for ICOL in range(1, N_[oN] + 1):
        JBGN = JA_[oJA+ICOL] + 1
        JEND = JA_[oJA+ICOL+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                if IA_[oIA+J] > ICOL:
                    NL = NL + 1
                    if ISYM_[oISYM] != 0:
                        NU = NU + 1
                else:
                    NU = NU + 1
    LOCIL = 11
    LOCJL = LOCIL + N_[oN] + 1
    LOCIU = LOCJL + NL
    LOCJU = LOCIU + NU
    LOCNR = LOCJU + N_[oN] + 1
    LOCNC = LOCNR + N_[oN]
    LOCIW = LOCNC + N_[oN]
    LOCL = 1
    LOCDIN = LOCL + NL
    LOCU = LOCDIN + N_[oN]
    LOCR = LOCU + NU
    LOCZ = LOCR + N_[oN]
    LOCP = LOCZ + N_[oN]
    LOCRR = LOCP + N_[oN]
    LOCZZ = LOCRR + N_[oN]
    LOCPP = LOCZZ + N_[oN]
    LOCDZ = LOCPP + N_[oN]
    LOCW = LOCDZ + N_[oN]
    dchkw((['DSLUBC'], 0), ([LOCIW], 0), _LENIW, ([LOCW], 0), _LENW, _IERR, _ITER, _ERR)
    if IERR_[oIERR] != 0:
        return
    IWORK_[oIWORK+1] = LOCIL
    IWORK_[oIWORK+2] = LOCJL
    IWORK_[oIWORK+3] = LOCIU
    IWORK_[oIWORK+4] = LOCJU
    IWORK_[oIWORK+5] = LOCL
    IWORK_[oIWORK+6] = LOCDIN
    IWORK_[oIWORK+7] = LOCU
    IWORK_[oIWORK+9] = LOCIW
    IWORK_[oIWORK+10] = LOCW
    dsilus(_N, _NELT, _IA, _JA, _A, _ISYM, ([NL], 0), (IWORK_, oIWORK+LOCIL), (IWORK_, oIWORK+LOCJL), (RWORK_, oRWORK+LOCL), (RWORK_, oRWORK+LOCDIN), ([NU], 0), (IWORK_, oIWORK+LOCIU), (IWORK_, oIWORK+LOCJU), (RWORK_, oRWORK+LOCU), (IWORK_, oIWORK+LOCNR), (IWORK_, oIWORK+LOCNC))
    dbcg(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, dsmv, dsmtv, dslui, dsluti, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, (RWORK_, oRWORK+LOCR), (RWORK_, oRWORK+LOCZ), (RWORK_, oRWORK+LOCP), (RWORK_, oRWORK+LOCRR), (RWORK_, oRWORK+LOCZZ), (RWORK_, oRWORK+LOCPP), (RWORK_, oRWORK+LOCDZ), _RWORK, _IWORK)
    return
