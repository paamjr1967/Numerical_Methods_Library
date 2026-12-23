from .._rt import _io, _isign, _pad
from .cdriv3 import cdriv3
from .xermsg import xermsg

EWTCOM = [1.0]

def cdriv1(_N, _T, _Y, _F, _TOUT, _MSTATE, _EPS, _WORK, _LENW, _IERFLG):
    """The function of CDRIV1 is to solve N (200 or fewer) ordinary differential equations of the form dY(I)/dT = F(Y(I),T), given the initial conditions Y(I) = YI.  CDRIV1 allows complex-valued differential equations."""
    N = _N[0][_N[1]]
    T_, oT = _T
    TOUT = _TOUT[0][_TOUT[1]]
    MSTATE_, oMSTATE = _MSTATE
    EPS_, oEPS = _EPS
    LENW = _LENW[0][_LENW[1]]
    IERFLG_, oIERFLG = _IERFLG
    ML_ = [0]
    MU_ = [0]
    NSTATE_ = [0]
    HMAX = 0.0
    I = LENIW = LENWCM = LNWCHK = NDE = NTASK = 0
    INTGR1 = '        '
    Y_, oY_ = _Y
    oY = oY_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK = [0]*250
    if abs(MSTATE_[oMSTATE]) == 0 or abs(MSTATE_[oMSTATE]) > 7:
        INTGR1 = _pad(_io.sformat('(I8)', [MSTATE_[oMSTATE]]), 8)
        IERFLG_[oIERFLG] = 26
        xermsg((['SLATEC'], 0), (['CDRIV1'], 0), (['Illegal input.  The magnitude of MSTATE, ' + INTGR1 + ', is not in the range 1 to 6 .'], 0), _IERFLG, ([1], 0))
        MSTATE_[oMSTATE] = _isign(7, MSTATE_[oMSTATE])
        return
    elif abs(MSTATE_[oMSTATE]) == 7:
        IERFLG_[oIERFLG] = 999
        xermsg((['SLATEC'], 0), (['CDRIV1'], 0), (['Illegal input.  The magnitude of MSTATE is 7 .'], 0), _IERFLG, ([2], 0))
        return
    if N > 200:
        INTGR1 = _pad(_io.sformat('(I8)', [N]), 8)
        IERFLG_[oIERFLG] = 21
        xermsg((['SLATEC'], 0), (['CDRIV1'], 0), (['Illegal input.  The number of equations, ' + INTGR1 + ', is greater than the maximum allowed: 200 .'], 0), _IERFLG, ([1], 0))
        MSTATE_[oMSTATE] = _isign(7, MSTATE_[oMSTATE])
        return
    if MSTATE_[oMSTATE] > 0:
        NSTATE_[0] = MSTATE_[oMSTATE]
        NTASK = 1
    else:
        NSTATE_[0] = -MSTATE_[oMSTATE]
        NTASK = 3
    HMAX = 2.0*abs(TOUT - T_[oT])
    LENIW = N + 50
    LENWCM = LENW - LENIW
    if LENWCM < N*N + 10*N + 250:
        LNWCHK = N*N + 10*N + 250 + LENIW
        INTGR1 = _pad(_io.sformat('(I8)', [LNWCHK]), 8)
        IERFLG_[oIERFLG] = 32
        xermsg((['SLATEC'], 0), (['CDRIV1'], 0), (['Insufficient storage allocated for the work array.  ' + 'The required storage is at least ' + INTGR1 + ' .'], 0), _IERFLG, ([1], 0))
        MSTATE_[oMSTATE] = _isign(7, MSTATE_[oMSTATE])
        return
    if NSTATE_[0] != 1:
        for I in range(1, LENIW + 1):
            IWORK[I-1] = int(WORK_[oWORK+I + LENWCM].real)
    cdriv3(_N, _T, _Y, _F, (NSTATE_, 0), _TOUT, ([NTASK], 0), ([0], 0), _EPS, (EWTCOM, 0), ([2], 0), ([2], 0), ([2], 0), ([0], 0), (ML_, 0), (MU_, 0), ([5], 0), ([HMAX], 0), _WORK, ([LENWCM], 0), (IWORK, 0), ([LENIW], 0), _F, _F, ([NDE], 0), ([1000], 0), _F, _F, _IERFLG)
    for I in range(1, LENIW + 1):
        WORK_[oWORK+I + LENWCM] = complex(IWORK[I-1])
    if NSTATE_[0] <= 4:
        MSTATE_[oMSTATE] = _isign(NSTATE_[0], MSTATE_[oMSTATE])
    elif NSTATE_[0] == 6:
        MSTATE_[oMSTATE] = _isign(5, MSTATE_[oMSTATE])
    elif IERFLG_[oIERFLG] == 11:
        MSTATE_[oMSTATE] = _isign(6, MSTATE_[oMSTATE])
    elif IERFLG_[oIERFLG] > 11:
        MSTATE_[oMSTATE] = _isign(7, MSTATE_[oMSTATE])
    return
