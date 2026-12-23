from .._rt import _io, _pad
from .ddes import ddes
from .xermsg import xermsg

def ddeabm(_DF, _NEQ, _T, _Y, _TOUT, _INFO, _RTOL, _ATOL, _IDID, _RWORK, _LRW, _IWORK, _LIW, _RPAR, _IPAR):
    """Solve an initial value problem in ordinary differential equations using an Adams-Bashforth method."""
    NEQ = _NEQ[0][_NEQ[1]]
    T_, oT = _T
    TOUT_, oTOUT = _TOUT
    IDID_, oIDID = _IDID
    LRW = _LRW[0][_LRW[1]]
    LIW = _LIW[0][_LIW[1]]
    START_ = [False]
    PHASE1_ = [False]
    NORND_ = [False]
    STIFF_ = [False]
    INTOUT_ = [False]
    IALPHA = IBETA = IDELSN = IFOURU = IG = IHOLD = IP = IPHI = IPSI = ISIG = ITOLD = ITSTAR = 0
    ITWOU = IV = IW = IWT = IYP = IYPOUT = IYY = IGI = IXOLD = 0
    XERN1 = '        '
    XERN3 = '                '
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
            xermsg((['SLATEC'], 0), (['DDEABM'], 0), (['AN APPARENT INFINITE LOOP HAS BEEN DETECTED.$$' + 'YOU HAVE MADE REPEATED CALLS AT T = ' + XERN3 + ' AND THE INTEGRATION HAS NOT ADVANCED.  CHECK THE ' + 'WAY YOU HAVE SET PARAMETERS FOR THE CALL TO THE ' + 'CODE, PARTICULARLY INFO(1).'], 0), ([13], 0), ([2], 0))
            return
    IDID_[oIDID] = 0
    if LRW < 130 + 21*NEQ:
        XERN1 = _pad(_io.sformat('(I8)', [LRW]), 8)
        xermsg((['SLATEC'], 0), (['DDEABM'], 0), (['THE LENGTH OF THE RWORK ' + 'ARRAY MUST BE AT LEAST 130 + 21*NEQ.$$' + 'YOU HAVE CALLED THE CODE WITH LRW = ' + XERN1], 0), ([1], 0), ([1], 0))
        IDID_[oIDID] = -33
    if LIW < 51:
        XERN1 = _pad(_io.sformat('(I8)', [LIW]), 8)
        xermsg((['SLATEC'], 0), (['DDEABM'], 0), (['THE LENGTH OF THE IWORK ' + 'ARRAY MUST BE AT LEAST 51.$$YOU HAVE CALLED THE CODE ' + 'WITH LIW = ' + XERN1], 0), ([2], 0), ([1], 0))
        IDID_[oIDID] = -33
    IYPOUT = 21
    ITSTAR = NEQ + 21
    IYP = 1 + ITSTAR
    IYY = NEQ + IYP
    IWT = NEQ + IYY
    IP = NEQ + IWT
    IPHI = NEQ + IP
    IALPHA = NEQ*16 + IPHI
    IBETA = 12 + IALPHA
    IPSI = 12 + IBETA
    IV = 12 + IPSI
    IW = 12 + IV
    ISIG = 12 + IW
    IG = 13 + ISIG
    IGI = 13 + IG
    IXOLD = 11 + IGI
    IHOLD = 1 + IXOLD
    ITOLD = 1 + IHOLD
    IDELSN = 1 + ITOLD
    ITWOU = 1 + IDELSN
    IFOURU = 1 + ITWOU
    RWORK_[oRWORK+ITSTAR] = T_[oT]
    if INFO_[oINFO+1] != 0:
        START_[0] = IWORK_[oIWORK+21] != -1
        PHASE1_[0] = IWORK_[oIWORK+22] != -1
        NORND_[0] = IWORK_[oIWORK+23] != -1
        STIFF_[0] = IWORK_[oIWORK+24] != -1
        INTOUT_[0] = IWORK_[oIWORK+25] != -1
    ddes(_DF, _NEQ, _T, _Y, _TOUT, _INFO, _RTOL, _ATOL, _IDID, (RWORK_, oRWORK+IYPOUT), (RWORK_, oRWORK+IYP), (RWORK_, oRWORK+IYY), (RWORK_, oRWORK+IWT), (RWORK_, oRWORK+IP), (RWORK_, oRWORK+IPHI), (RWORK_, oRWORK+IALPHA), (RWORK_, oRWORK+IBETA), (RWORK_, oRWORK+IPSI), (RWORK_, oRWORK+IV), (RWORK_, oRWORK+IW), (RWORK_, oRWORK+ISIG), (RWORK_, oRWORK+IG), (RWORK_, oRWORK+IGI), (RWORK_, oRWORK+11), (RWORK_, oRWORK+12), (RWORK_, oRWORK+13), (RWORK_, oRWORK+IXOLD), (RWORK_, oRWORK+IHOLD), (RWORK_, oRWORK+ITOLD), (RWORK_, oRWORK+IDELSN), (RWORK_, oRWORK+1), (RWORK_, oRWORK+ITWOU), (RWORK_, oRWORK+IFOURU), (START_, 0), (PHASE1_, 0), (NORND_, 0), (STIFF_, 0), (INTOUT_, 0), (IWORK_, oIWORK+26), (IWORK_, oIWORK+27), (IWORK_, oIWORK+28), (IWORK_, oIWORK+29), (IWORK_, oIWORK+30), (IWORK_, oIWORK+31), (IWORK_, oIWORK+32), (IWORK_, oIWORK+33), (IWORK_, oIWORK+34), (IWORK_, oIWORK+35), (IWORK_, oIWORK+45), _RPAR, _IPAR)
    IWORK_[oIWORK+21] = -1
    if START_[0]:
        IWORK_[oIWORK+21] = 1
    IWORK_[oIWORK+22] = -1
    if PHASE1_[0]:
        IWORK_[oIWORK+22] = 1
    IWORK_[oIWORK+23] = -1
    if NORND_[0]:
        IWORK_[oIWORK+23] = 1
    IWORK_[oIWORK+24] = -1
    if STIFF_[0]:
        IWORK_[oIWORK+24] = 1
    IWORK_[oIWORK+25] = -1
    if INTOUT_[0]:
        IWORK_[oIWORK+25] = 1
    if IDID_[oIDID] != -2:
        IWORK_[oIWORK+LIW] = IWORK_[oIWORK+LIW] + 1
    if T_[oT] != RWORK_[oRWORK+ITSTAR]:
        IWORK_[oIWORK+LIW] = 0
    return
