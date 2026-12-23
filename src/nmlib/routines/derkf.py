from .._rt import _io, _pad
from .derkfs import derkfs
from .xermsg import xermsg

def derkf(_F, _NEQ, _T, _Y, _TOUT, _INFO, _RTOL, _ATOL, _IDID, _RWORK, _LRW, _IWORK, _LIW, _RPAR, _IPAR):
    """Solve an initial value problem in ordinary differential equations using a Runge-Kutta-Fehlberg scheme."""
    NEQ = _NEQ[0][_NEQ[1]]
    T_, oT = _T
    TOUT = _TOUT[0][_TOUT[1]]
    IDID_, oIDID = _IDID
    LRW = _LRW[0][_LRW[1]]
    LIW = _LIW[0][_LIW[1]]
    STIFF_ = [False]
    NONSTF_ = [False]
    XERN1 = '        '
    XERN3 = '                '
    KH = KTF = KYP = KTSTAR = KF1 = KF2 = KF3 = KF4 = KF5 = KYS = KTO = KDI = 0
    KU = KRER = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    INFO_, oINFO_ = _INFO
    oINFO = oINFO_ - 1
    RTOL_, oRTOL_ = _RTOL
    oRTOL = oRTOL_ - 1
    ATOL_, oATOL_ = _ATOL
    oATOL = oATOL_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    if INFO_[oINFO+1] == 0:
        IWORK_[oIWORK+LIW] = 0
    if IWORK_[oIWORK+LIW] >= 5:
        if T_[oT] == RWORK_[oRWORK+21 + NEQ]:
            XERN3 = _pad(_io.sformat('(1PE15.6)', [T_[oT]]), 16)
            xermsg((['SLATEC'], 0), (['DERKF'], 0), (['AN APPARENT INFINITE LOOP HAS BEEN DETECTED.$$' + 'YOU HAVE MADE REPEATED CALLS AT  T = ' + XERN3 + ' AND THE INTEGRATION HAS NOT ADVANCED.  CHECK THE ' + 'WAY YOU HAVE SET PARAMETERS FOR THE CALL TO THE ' + 'CODE, PARTICULARLY INFO(1).'], 0), ([13], 0), ([2], 0))
            return
    IDID_[oIDID] = 0
    if LRW < 30 + 7*NEQ:
        XERN1 = _pad(_io.sformat('(I8)', [LRW]), 8)
        xermsg((['SLATEC'], 0), (['DERKF'], 0), (['LENGTH OF RWORK ARRAY ' + 'MUST BE AT LEAST  30 + 7*NEQ.  YOU HAVE CALLED THE ' + 'CODE WITH  LRW = ' + XERN1], 0), ([1], 0), ([1], 0))
        IDID_[oIDID] = -33
    if LIW < 34:
        XERN1 = _pad(_io.sformat('(I8)', [LIW]), 8)
        xermsg((['SLATEC'], 0), (['DERKF'], 0), (['LENGTH OF IWORK ARRAY ' + 'MUST BE AT LEAST  34.  YOU HAVE CALLED THE CODE WITH ' + 'LIW = ' + XERN1], 0), ([2], 0), ([1], 0))
        IDID_[oIDID] = -33
    KH = 11
    KTF = 12
    KYP = 21
    KTSTAR = KYP + NEQ
    KF1 = KTSTAR + 1
    KF2 = KF1 + NEQ
    KF3 = KF2 + NEQ
    KF4 = KF3 + NEQ
    KF5 = KF4 + NEQ
    KYS = KF5 + NEQ
    KTO = KYS + NEQ
    KDI = KTO + 1
    KU = KDI + 1
    KRER = KU + 1
    RWORK_[oRWORK+KTSTAR] = T_[oT]
    if INFO_[oINFO+1] != 0:
        STIFF_[0] = IWORK_[oIWORK+25] == 0
        NONSTF_[0] = IWORK_[oIWORK+26] == 0
    derkfs(_F, _NEQ, _T, _Y, _TOUT, _INFO, _RTOL, _ATOL, _IDID, (RWORK_, oRWORK+KH), (RWORK_, oRWORK+KTF), (RWORK_, oRWORK+KYP), (RWORK_, oRWORK+KF1), (RWORK_, oRWORK+KF2), (RWORK_, oRWORK+KF3), (RWORK_, oRWORK+KF4), (RWORK_, oRWORK+KF5), (RWORK_, oRWORK+KYS), (RWORK_, oRWORK+KTO), (RWORK_, oRWORK+KDI), (RWORK_, oRWORK+KU), (RWORK_, oRWORK+KRER), (IWORK_, oIWORK+21), (IWORK_, oIWORK+22), (IWORK_, oIWORK+23), (IWORK_, oIWORK+24), (STIFF_, 0), (NONSTF_, 0), (IWORK_, oIWORK+27), (IWORK_, oIWORK+28), _RPAR, _IPAR)
    IWORK_[oIWORK+25] = 1
    if STIFF_[0]:
        IWORK_[oIWORK+25] = 0
    IWORK_[oIWORK+26] = 1
    if NONSTF_[0]:
        IWORK_[oIWORK+26] = 0
    if IDID_[oIDID] != -2:
        IWORK_[oIWORK+LIW] = IWORK_[oIWORK+LIW] + 1
    if T_[oT] != RWORK_[oRWORK+KTSTAR]:
        IWORK_[oIWORK+LIW] = 0
    return
