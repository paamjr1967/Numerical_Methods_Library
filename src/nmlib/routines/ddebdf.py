from .._rt import _common, _io, _pad
from .dlsod import dlsod
from .xermsg import xermsg

C_DDEBD1 = _common('DDEBD1', 251)

def ddebdf(_DF, _NEQ, _T, _Y, _TOUT, _INFO, _RTOL, _ATOL, _IDID, _RWORK, _LRW, _IWORK, _LIW, _RPAR, _IPAR, _DJAC):
    """Solve an initial value problem in ordinary differential equations using backward differentiation formulas.  It is intended primarily for stiff problems."""
    NEQ = _NEQ[0][_NEQ[1]]
    T_, oT = _T
    TOUT_, oTOUT = _TOUT
    IDID_, oIDID = _IDID
    LRW = _LRW[0][_LRW[1]]
    LIW = _LIW[0][_LIW[1]]
    INTOUT_ = [False]
    ICOMI = ICOMR = IDELSN = IINOUT = ILRW = ITSTAR = IYPOUT = ML = MU = 0
    XERN1 = XERN2 = '        '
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
            xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['AN APPARENT INFINITE LOOP HAS BEEN DETECTED.$$' + 'YOU HAVE MADE REPEATED CALLS AT T = ' + XERN3 + ' AND THE INTEGRATION HAS NOT ADVANCED.  CHECK THE ' + 'WAY YOU HAVE SET PARAMETERS FOR THE CALL TO THE ' + 'CODE, PARTICULARLY INFO(1).'], 0), ([13], 0), ([2], 0))
            return
    IDID_[oIDID] = 0
    if INFO_[oINFO+1] != 0 and INFO_[oINFO+1] != 1:
        XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+1]]), 8)
        xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['INFO(1) MUST BE SET TO 0 ' + 'FOR THE  START OF A NEW PROBLEM, AND MUST BE SET TO 1 ' + 'FOLLOWING AN INTERRUPTED TASK.  YOU ARE ATTEMPTING TO ' + 'CONTINUE THE INTEGRATION ILLEGALLY BY CALLING THE ' + 'CODE WITH  INFO(1) = ' + XERN1], 0), ([3], 0), ([1], 0))
        IDID_[oIDID] = -33
    if INFO_[oINFO+2] != 0 and INFO_[oINFO+2] != 1:
        XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+2]]), 8)
        xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['INFO(2) MUST BE 0 OR 1 ' + 'INDICATING SCALAR AND VECTOR ERROR TOLERANCES, ' + 'RESPECTIVELY.  YOU HAVE CALLED THE CODE WITH INFO(2) = ' + XERN1], 0), ([4], 0), ([1], 0))
        IDID_[oIDID] = -33
    if INFO_[oINFO+3] != 0 and INFO_[oINFO+3] != 1:
        XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+3]]), 8)
        xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['INFO(3) MUST BE 0 OR 1 ' + 'INDICATING THE INTERVAL OR INTERMEDIATE-OUTPUT MODE OF ' + 'INTEGRATION, RESPECTIVELY.  YOU HAVE CALLED THE CODE ' + 'WITH  INFO(3) = ' + XERN1], 0), ([5], 0), ([1], 0))
        IDID_[oIDID] = -33
    if INFO_[oINFO+4] != 0 and INFO_[oINFO+4] != 1:
        XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+4]]), 8)
        xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['INFO(4) MUST BE 0 OR 1 ' + 'INDICATING WHETHER OR NOT THE INTEGRATION INTERVAL IS ' + 'TO BE RESTRICTED BY A POINT TSTOP.  YOU HAVE CALLED ' + 'THE CODE WITH INFO(4) = ' + XERN1], 0), ([14], 0), ([1], 0))
        IDID_[oIDID] = -33
    if INFO_[oINFO+5] != 0 and INFO_[oINFO+5] != 1:
        XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+5]]), 8)
        xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['INFO(5) MUST BE 0 OR 1 ' + 'INDICATING WHETHER THE CODE IS TOLD TO FORM THE ' + 'JACOBIAN MATRIX BY NUMERICAL DIFFERENCING OR YOU ' + 'PROVIDE A SUBROUTINE TO EVALUATE IT ANALYTICALLY.  ' + 'YOU HAVE CALLED THE CODE WITH INFO(5) = ' + XERN1], 0), ([15], 0), ([1], 0))
        IDID_[oIDID] = -33
    if INFO_[oINFO+6] != 0 and INFO_[oINFO+6] != 1:
        XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+6]]), 8)
        xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['INFO(6) MUST BE 0 OR 1 ' + 'INDICATING WHETHER THE CODE IS TOLD TO TREAT THE ' + 'JACOBIAN AS A FULL (DENSE) MATRIX OR AS HAVING A ' + 'SPECIAL BANDED STRUCTURE.  YOU HAVE CALLED THE CODE ' + 'WITH INFO(6) = ' + XERN1], 0), ([16], 0), ([1], 0))
        IDID_[oIDID] = -33
    ILRW = NEQ
    if INFO_[oINFO+6] != 0:
        ML = IWORK_[oIWORK+1]
        MU = IWORK_[oIWORK+2]
        ILRW = 2*ML + MU + 1
        if ML < 0 or ML >= NEQ or MU < 0 or MU >= NEQ:
            XERN1 = _pad(_io.sformat('(I8)', [ML]), 8)
            XERN2 = _pad(_io.sformat('(I8)', [MU]), 8)
            xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['YOU HAVE SET INFO(6) ' + '= 1, TELLING THE CODE THAT THE JACOBIAN MATRIX HAS ' + 'A SPECIAL BANDED STRUCTURE.  HOWEVER, THE LOWER ' + '(UPPER) BANDWIDTHS  ML (MU) VIOLATE THE CONSTRAINTS ' + 'ML,MU .GE. 0 AND  ML,MU .LT. NEQ.  YOU HAVE CALLED ' + 'THE CODE WITH ML = ' + XERN1 + ' AND MU = ' + XERN2], 0), ([17], 0), ([1], 0))
            IDID_[oIDID] = -33
    if LRW < 250 + (10 + ILRW)*NEQ:
        XERN1 = _pad(_io.sformat('(I8)', [LRW]), 8)
        if INFO_[oINFO+6] == 0:
            xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['LENGTH OF ARRAY RWORK ' + 'MUST BE AT LEAST 250 + 10*NEQ + NEQ*NEQ.$$' + 'YOU HAVE CALLED THE CODE WITH  LRW = ' + XERN1], 0), ([1], 0), ([1], 0))
        else:
            xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['LENGTH OF ARRAY RWORK ' + 'MUST BE AT LEAST 250 + 10*NEQ + (2*ML+MU+1)*NEQ.$$' + 'YOU HAVE CALLED THE CODE WITH  LRW = ' + XERN1], 0), ([18], 0), ([1], 0))
        IDID_[oIDID] = -33
    if LIW < 56 + NEQ:
        XERN1 = _pad(_io.sformat('(I8)', [LIW]), 8)
        xermsg((['SLATEC'], 0), (['DDEBDF'], 0), (['LENGTH OF ARRAY IWORK ' + 'BE AT LEAST  56 + NEQ.  YOU HAVE CALLED THE CODE WITH ' + 'LIW = ' + XERN1], 0), ([2], 0), ([1], 0))
        IDID_[oIDID] = -33
    ICOMI = 21 + NEQ
    IINOUT = ICOMI + 33
    IYPOUT = 21
    ITSTAR = 21 + NEQ
    ICOMR = 22 + NEQ
    if INFO_[oINFO+1] != 0:
        INTOUT_[0] = IWORK_[oIWORK+IINOUT] != -1
    C_DDEBD1[220] = ICOMR + 218
    C_DDEBD1[221] = C_DDEBD1[220] + 6*NEQ
    C_DDEBD1[223] = C_DDEBD1[221] + NEQ
    C_DDEBD1[222] = C_DDEBD1[223] + NEQ
    C_DDEBD1[224] = C_DDEBD1[222] + NEQ
    IDELSN = C_DDEBD1[224] + 2 + ILRW*NEQ
    C_DDEBD1[226] = INFO_[oINFO+1]
    C_DDEBD1[227] = INFO_[oINFO+2]
    C_DDEBD1[228] = INFO_[oINFO+3]
    C_DDEBD1[229] = INFO_[oINFO+4]
    C_DDEBD1[230] = INFO_[oINFO+5]
    C_DDEBD1[231] = INFO_[oINFO+6]
    RWORK_[oRWORK+ITSTAR] = T_[oT]
    dlsod(_DF, _NEQ, _T, _Y, _TOUT, _RTOL, _ATOL, _IDID, (RWORK_, oRWORK+IYPOUT), (RWORK_, oRWORK+C_DDEBD1[220]), (RWORK_, oRWORK+C_DDEBD1[220]), (RWORK_, oRWORK+C_DDEBD1[221]), (RWORK_, oRWORK+C_DDEBD1[223]), (RWORK_, oRWORK+C_DDEBD1[222]), (RWORK_, oRWORK+C_DDEBD1[224]), (IWORK_, oIWORK+1), _DJAC, (INTOUT_, 0), (RWORK_, oRWORK+1), (RWORK_, oRWORK+12), (RWORK_, oRWORK+IDELSN), _RPAR, _IPAR)
    IWORK_[oIWORK+IINOUT] = -1
    if INTOUT_[0]:
        IWORK_[oIWORK+IINOUT] = 1
    if IDID_[oIDID] != -2:
        IWORK_[oIWORK+LIW] = IWORK_[oIWORK+LIW] + 1
    if T_[oT] != RWORK_[oRWORK+ITSTAR]:
        IWORK_[oIWORK+LIW] = 0
    RWORK_[oRWORK+11] = C_DDEBD1[212]
    RWORK_[oRWORK+13] = C_DDEBD1[216]
    INFO_[oINFO+1] = C_DDEBD1[226]
    return
