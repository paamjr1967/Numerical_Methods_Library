from .._rt import _io, _isign, _pad
from .cdriv3 import cdriv3
from .xermsg import xermsg

def cdriv2(_N, _T, _Y, _F, _TOUT, _MSTATE, _NROOT, _EPS, _EWT, _MINT, _WORK, _LENW, _IWORK, _LENIW, _G, _IERFLG):
    """The function of CDRIV2 is to solve N ordinary differential equations of the form dY(I)/dT = F(Y(I),T), given the initial conditions Y(I) = YI.  The program has options to allow the solution of both stiff and non-stiff differential equations.  CDRIV2 allows complex-valued differential equations."""
    N = _N[0][_N[1]]
    T_, oT = _T
    TOUT = _TOUT[0][_TOUT[1]]
    MSTATE_, oMSTATE = _MSTATE
    NROOT = _NROOT[0][_NROOT[1]]
    EPS_, oEPS = _EPS
    EWT = _EWT[0][_EWT[1]]
    MINT = _MINT[0][_MINT[1]]
    LENW = _LENW[0][_LENW[1]]
    LENIW = _LENIW[0][_LENIW[1]]
    IERFLG_, oIERFLG = _IERFLG
    ML_ = [0]
    MU_ = [0]
    NSTATE_ = [0]
    HMAX = 0.0
    IERROR = MITER = MXORD = NDE = NTASK = 0
    INTGR1 = '        '
    Y_, oY_ = _Y
    oY = oY_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    EWTCOM = [0.0]
    if abs(MSTATE_[oMSTATE]) == 9:
        IERFLG_[oIERFLG] = 999
        xermsg((['SLATEC'], 0), (['CDRIV2'], 0), (['Illegal input.  The magnitude of MSTATE IS 9 .'], 0), _IERFLG, ([2], 0))
        return
    elif abs(MSTATE_[oMSTATE]) == 0 or abs(MSTATE_[oMSTATE]) > 9:
        INTGR1 = _pad(_io.sformat('(I8)', [MSTATE_[oMSTATE]]), 8)
        IERFLG_[oIERFLG] = 26
        xermsg((['SLATEC'], 0), (['CDRIV2'], 0), (['Illegal input.  The magnitude of MSTATE, ' + INTGR1 + ' is not in the range 1 to 8 .'], 0), _IERFLG, ([1], 0))
        MSTATE_[oMSTATE] = _isign(9, MSTATE_[oMSTATE])
        return
    if MINT < 1 or MINT > 3:
        INTGR1 = _pad(_io.sformat('(I8)', [MINT]), 8)
        IERFLG_[oIERFLG] = 23
        xermsg((['SLATEC'], 0), (['CDRIV2'], 0), (['Illegal input.  Improper value for the integration method ' + 'flag, ' + INTGR1 + ' .'], 0), _IERFLG, ([1], 0))
        MSTATE_[oMSTATE] = _isign(9, MSTATE_[oMSTATE])
        return
    if MSTATE_[oMSTATE] >= 0:
        NSTATE_[0] = MSTATE_[oMSTATE]
        NTASK = 1
    else:
        NSTATE_[0] = -MSTATE_[oMSTATE]
        NTASK = 3
    EWTCOM[0] = EWT
    if EWT != 0.0:
        IERROR = 3
    else:
        IERROR = 2
    if MINT == 1:
        MITER = 0
        MXORD = 12
    elif MINT == 2:
        MITER = 2
        MXORD = 5
    elif MINT == 3:
        MITER = 2
        MXORD = 12
    HMAX = 2.0*abs(TOUT - T_[oT])
    cdriv3(_N, _T, _Y, _F, (NSTATE_, 0), _TOUT, ([NTASK], 0), _NROOT, _EPS, (EWTCOM, 0), ([IERROR], 0), _MINT, ([MITER], 0), ([0], 0), (ML_, 0), (MU_, 0), ([MXORD], 0), ([HMAX], 0), _WORK, _LENW, _IWORK, _LENIW, _F, _F, ([NDE], 0), ([1000], 0), _G, _F, _IERFLG)
    if NSTATE_[0] <= 7:
        MSTATE_[oMSTATE] = _isign(NSTATE_[0], MSTATE_[oMSTATE])
    elif NSTATE_[0] == 11:
        MSTATE_[oMSTATE] = _isign(8, MSTATE_[oMSTATE])
    elif NSTATE_[0] > 11:
        MSTATE_[oMSTATE] = _isign(9, MSTATE_[oMSTATE])
    return
