from .._rt import _common, _io, _pad, _sign, sqrt
from .d1mach import d1mach
from .dhstrt import dhstrt
from .dintyd import dintyd
from .dstod import dstod
from .dvnrms import dvnrms
from .xermsg import xermsg

C_DDEBD1 = _common('DDEBD1', 251)
MAXNUM = 500

def dlsod(_DF, _NEQ, _T, _Y, _TOUT, _RTOL, _ATOL, _IDID, _YPOUT, _YH, _YH1, _EWT, _SAVF, _ACOR, _WM, _IWM, _DJAC, _INTOUT, _TSTOP, _TOLFAC, _DELSGN, _RPAR, _IPAR):
    """Subsidiary to DDEBDF"""
    NEQ = _NEQ[0][_NEQ[1]]
    T_, oT = _T
    TOUT_, oTOUT = _TOUT
    IDID_, oIDID = _IDID
    INTOUT_, oINTOUT = _INTOUT
    TSTOP = _TSTOP[0][_TSTOP[1]]
    TOLFAC_, oTOLFAC = _TOLFAC
    DELSGN_, oDELSGN = _DELSGN
    INTFLG_ = [0]
    K = L = LTOL = NATOLP = NRTOLP = 0
    ABSDEL = BIG = DEL = DT = HA = TOL = 0.0
    XERN1 = '        '
    XERN3 = XERN4 = '                '
    Y_, oY_ = _Y
    oY = oY_ - 1
    RTOL_, oRTOL_ = _RTOL
    oRTOL = oRTOL_ - 1
    ATOL_, oATOL_ = _ATOL
    oATOL = oATOL_ - 1
    YPOUT_, oYPOUT_ = _YPOUT
    oYPOUT = oYPOUT_ - 1
    YH_, oYH_ = _YH
    s1YH = NEQ
    oYH = oYH_ - s1YH - 1
    YH1_, oYH1_ = _YH1
    oYH1 = oYH1_ - 1
    EWT_, oEWT_ = _EWT
    oEWT = oEWT_ - 1
    SAVF_, oSAVF_ = _SAVF
    oSAVF = oSAVF_ - 1
    ACOR_, oACOR_ = _ACOR
    oACOR = oACOR_ - 1
    WM_, oWM_ = _WM
    oWM = oWM_ - 1
    IWM_, oIWM_ = _IWM
    oIWM = oIWM_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if C_DDEBD1[226] == 0:
                C_DDEBD1[217] = d1mach(([4], 0))
                WM_[oWM+1] = sqrt(C_DDEBD1[217])
                C_DDEBD1[218] = 0
                C_DDEBD1[219] = 0
                C_DDEBD1[225] = 0
                INTOUT_[oINTOUT] = False
                C_DDEBD1[239] = 0
                C_DDEBD1[242] = 2
                C_DDEBD1[244] = 5
                if C_DDEBD1[230] == 0 and C_DDEBD1[231] == 0:
                    C_DDEBD1[243] = 2
                if C_DDEBD1[230] == 1 and C_DDEBD1[231] == 0:
                    C_DDEBD1[243] = 1
                if C_DDEBD1[230] == 0 and C_DDEBD1[231] == 1:
                    C_DDEBD1[243] = 5
                if C_DDEBD1[230] == 1 and C_DDEBD1[231] == 1:
                    C_DDEBD1[243] = 4
                C_DDEBD1[245] = NEQ
                C_DDEBD1[247] = 0
                C_DDEBD1[249] = 0
                C_DDEBD1[214] = 0.0
                C_DDEBD1[246] = 1
                C_DDEBD1[212] = 1.0
                C_DDEBD1[226] = 1
            if NEQ < 1:
                XERN1 = _pad(_io.sformat('(I8)', [NEQ]), 8)
                xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, THE NUMBER OF EQUATIONS MUST BE A ' + 'POSITIVE INTEGER.$$YOU HAVE CALLED THE CODE WITH NEQ = ' + XERN1], 0), ([6], 0), ([1], 0))
                IDID_[oIDID] = -33
            NRTOLP = 0
            NATOLP = 0
            for K in range(1, NEQ + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if NRTOLP <= 0:
                            if RTOL_[oRTOL+K] < 0.0:
                                XERN1 = _pad(_io.sformat('(I8)', [K]), 8)
                                XERN3 = _pad(_io.sformat('(1PE15.6)', [RTOL_[oRTOL+K]]), 16)
                                xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, THE RELATIVE ERROR TOLERANCES MUST ' + 'BE NON-NEGATIVE.$$YOU HAVE CALLED THE CODE WITH ' + 'RTOL(' + XERN1 + ') = ' + XERN3 + '$$IN THE ' + 'CASE OF VECTOR ERROR TOLERANCES, NO FURTHER ' + 'CHECKING OF RTOL COMPONENTS IS DONE.'], 0), ([7], 0), ([1], 0))
                                IDID_[oIDID] = -33
                                if NATOLP > 0:
                                    _p1 = 70
                                    _j = 70
                                    break
                                NRTOLP = 1
                            elif NATOLP > 0:
                                _p2 = 50
                                continue
                        if ATOL_[oATOL+K] < 0.0:
                            XERN1 = _pad(_io.sformat('(I8)', [K]), 8)
                            XERN3 = _pad(_io.sformat('(1PE15.6)', [ATOL_[oATOL+K]]), 16)
                            xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, THE ABSOLUTE ERROR ' + 'TOLERANCES MUST BE NON-NEGATIVE.$$YOU HAVE CALLED ' + 'THE CODE WITH ATOL(' + XERN1 + ') = ' + XERN3 + '$$IN THE CASE OF VECTOR ERROR TOLERANCES, NO FURTHER ' + 'CHECKING OF ATOL COMPONENTS IS DONE.'], 0), ([8], 0), ([1], 0))
                            IDID_[oIDID] = -33
                            if NRTOLP > 0:
                                _p1 = 70
                                _j = 70
                                break
                            NATOLP = 1
                        _p2 = 50
                    if _p2 == 50:
                        if C_DDEBD1[227] == 0:
                            _p1 = 70
                            _j = 70
                            break
                    break
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 70
        if _p1 == 70:
            if C_DDEBD1[229] == 1:
                if _sign(1.0, TOUT_[oTOUT] - T_[oT]) != _sign(1.0, TSTOP - T_[oT]) or abs(TOUT_[oTOUT] - T_[oT]) > abs(TSTOP - T_[oT]):
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [TOUT_[oTOUT]]), 16)
                    XERN4 = _pad(_io.sformat('(1PE15.6)', [TSTOP]), 16)
                    xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, YOU HAVE CALLED THE ' + 'CODE WITH TOUT = ' + XERN3 + '$$BUT YOU HAVE ' + 'ALSO TOLD THE CODE NOT TO INTEGRATE PAST THE POINT ' + 'TSTOP = ' + XERN4 + ' BY SETTING INFO(4) = 1.$$' + 'THESE INSTRUCTIONS CONFLICT.'], 0), ([14], 0), ([1], 0))
                    IDID_[oIDID] = -33
            if C_DDEBD1[219] != 0:
                if T_[oT] == TOUT_[oTOUT]:
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [T_[oT]]), 16)
                    xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, YOU HAVE CALLED THE CODE WITH T = TOUT = ' + XERN3 + '$$THIS IS NOT ALLOWED ON CONTINUATION CALLS.'], 0), ([9], 0), ([1], 0))
                    IDID_[oIDID] = -33
                if T_[oT] != C_DDEBD1[0]:
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [C_DDEBD1[0]]), 16)
                    XERN4 = _pad(_io.sformat('(1PE15.6)', [T_[oT]]), 16)
                    xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, YOU HAVE CHANGED THE VALUE OF T FROM ' + XERN3 + ' TO ' + XERN4 + '  THIS IS NOT ALLOWED ON CONTINUATION CALLS.'], 0), ([10], 0), ([1], 0))
                    IDID_[oIDID] = -33
                if C_DDEBD1[219] != 1:
                    if DELSGN_[oDELSGN]*(TOUT_[oTOUT] - T_[oT]) < 0.0:
                        XERN3 = _pad(_io.sformat('(1PE15.6)', [TOUT_[oTOUT]]), 16)
                        xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, BY CALLING THE CODE WITH TOUT = ' + XERN3 + ' YOU ARE ATTEMPTING TO CHANGE THE ' + 'DIRECTION OF INTEGRATION.$$THIS IS NOT ALLOWED ' + 'WITHOUT RESTARTING.'], 0), ([11], 0), ([1], 0))
                        IDID_[oIDID] = -33
            if IDID_[oIDID] == -33:
                if C_DDEBD1[218] != -33:
                    C_DDEBD1[218] = -33
                    C_DDEBD1[226] = -1
                else:
                    xermsg((['SLATEC'], 0), (['DLSOD'], 0), (['IN DDEBDF, INVALID INPUT WAS DETECTED ON ' + 'SUCCESSIVE ENTRIES.  IT IS IMPOSSIBLE TO PROCEED ' + 'BECAUSE YOU HAVE NOT CORRECTED THE PROBLEM, ' + 'SO EXECUTION IS BEING TERMINATED.'], 0), ([12], 0), ([2], 0))
                return
            for K in range(1, NEQ + 1):
                if not RTOL_[oRTOL+K] + ATOL_[oATOL+K] > 0.0:
                    RTOL_[oRTOL+K] = 100.0*C_DDEBD1[217]
                    IDID_[oIDID] = -2
                if C_DDEBD1[227] == 0:
                    _p1 = 190
                    _j = 190
                    break
            if _j:
                _j = 0; continue
            _p1 = 190
        if _p1 == 190:
            if IDID_[oIDID] == -2:
                C_DDEBD1[226] = -1
                return
            if C_DDEBD1[219] != 0:
                if C_DDEBD1[219] == 1:
                    _p1 = 230
                    continue
                _p1 = 260
                continue
            C_DDEBD1[219] = 1
            _DF(_T, _Y, (YH_, oYH+2*s1YH+1), _RPAR, _IPAR)
            C_DDEBD1[248] = 1
            if T_[oT] == TOUT_[oTOUT]:
                IDID_[oIDID] = 2
                for L in range(1, NEQ + 1):
                    YPOUT_[oYPOUT+L] = YH_[oYH+L+2*s1YH]
                C_DDEBD1[0] = T_[oT]
                return
            _p1 = 230
        if _p1 == 230:
            LTOL = 1
            for L in range(1, NEQ + 1):
                if C_DDEBD1[227] == 1:
                    LTOL = L
                TOL = RTOL_[oRTOL+LTOL]*abs(Y_[oY+L]) + ATOL_[oATOL+LTOL]
                if TOL == 0.0:
                    _p1 = 390
                    _j = 390
                    break
                EWT_[oEWT+L] = TOL
            if _j:
                _j = 0; continue
            BIG = sqrt(d1mach(([2], 0)))
            dhstrt(_DF, _NEQ, _T, _TOUT, _Y, (YH_, oYH+2*s1YH+1), _EWT, ([1], 0), (C_DDEBD1, 217), ([BIG], 0), (YH_, oYH+3*s1YH+1), (YH_, oYH+4*s1YH+1), (YH_, oYH+5*s1YH+1), (YH_, oYH+6*s1YH+1), _RPAR, _IPAR, (C_DDEBD1, 212))
            DELSGN_[oDELSGN] = _sign(1.0, TOUT_[oTOUT] - T_[oT])
            C_DDEBD1[216] = T_[oT]
            for L in range(1, NEQ + 1):
                YH_[oYH+L+s1YH] = Y_[oY+L]
                YH_[oYH+L+2*s1YH] = C_DDEBD1[212]*YH_[oYH+L+2*s1YH]
            C_DDEBD1[219] = 2
            _p1 = 260
        if _p1 == 260:
            DEL = TOUT_[oTOUT] - T_[oT]
            ABSDEL = abs(DEL)
            _p1 = 270
        if _p1 == 270:
            if not abs(C_DDEBD1[216] - T_[oT]) < ABSDEL:
                dintyd(_TOUT, ([0], 0), _YH, _NEQ, _Y, (INTFLG_, 0))
                dintyd(_TOUT, ([1], 0), _YH, _NEQ, _YPOUT, (INTFLG_, 0))
                IDID_[oIDID] = 3
                if C_DDEBD1[216] == TOUT_[oTOUT]:
                    IDID_[oIDID] = 2
                    INTOUT_[oINTOUT] = False
                T_[oT] = TOUT_[oTOUT]
                C_DDEBD1[0] = T_[oT]
                return
            if C_DDEBD1[229] == 1:
                if abs(TSTOP - C_DDEBD1[216]) >= 100.0*C_DDEBD1[217]*abs(C_DDEBD1[216]):
                    _p1 = 310
                    continue
                DT = TOUT_[oTOUT] - C_DDEBD1[216]
                for L in range(1, NEQ + 1):
                    Y_[oY+L] = YH_[oYH+L+s1YH] + DT/C_DDEBD1[212]*YH_[oYH+L+2*s1YH]
                _DF(_TOUT, _Y, _YPOUT, _RPAR, _IPAR)
                C_DDEBD1[248] = C_DDEBD1[248] + 1
                IDID_[oIDID] = 3
                T_[oT] = TOUT_[oTOUT]
                C_DDEBD1[0] = T_[oT]
                return
            _p1 = 310
        if _p1 == 310:
            if not (C_DDEBD1[228] == 0 or not INTOUT_[oINTOUT]):
                IDID_[oIDID] = 1
            else:
                if not C_DDEBD1[225] <= MAXNUM:
                    IDID_[oIDID] = -1
                    C_DDEBD1[225] = 0
                    C_DDEBD1[226] = -1
                    _p1 = 370
                    continue
                C_DDEBD1[213] = 100.0*C_DDEBD1[217]*abs(C_DDEBD1[216])
                HA = max(abs(C_DDEBD1[212]), C_DDEBD1[213])
                if C_DDEBD1[229] == 1:
                    HA = min(HA, abs(TSTOP - C_DDEBD1[216]))
                C_DDEBD1[212] = _sign(HA, C_DDEBD1[212])
                LTOL = 1
                for L in range(1, NEQ + 1):
                    if C_DDEBD1[227] == 1:
                        LTOL = L
                    EWT_[oEWT+L] = RTOL_[oRTOL+LTOL]*abs(YH_[oYH+L+s1YH]) + ATOL_[oATOL+LTOL]
                    if EWT_[oEWT+L] <= 0.0:
                        _p1 = 380
                        _j = 380
                        break
                if _j:
                    _j = 0; continue
                TOLFAC_[oTOLFAC] = C_DDEBD1[217]*dvnrms(_NEQ, _YH, _EWT)
                if TOLFAC_[oTOLFAC] <= 1.0:
                    _p1 = 400
                    continue
                IDID_[oIDID] = -2
                TOLFAC_[oTOLFAC] = 2.0*TOLFAC_[oTOLFAC]
                RTOL_[oRTOL+1] = TOLFAC_[oTOLFAC]*RTOL_[oRTOL+1]
                ATOL_[oATOL+1] = TOLFAC_[oTOLFAC]*ATOL_[oATOL+1]
                if C_DDEBD1[227] != 0:
                    for L in range(2, NEQ + 1):
                        RTOL_[oRTOL+L] = TOLFAC_[oTOLFAC]*RTOL_[oRTOL+L]
                        ATOL_[oATOL+L] = TOLFAC_[oTOLFAC]*ATOL_[oATOL+L]
                C_DDEBD1[226] = -1
            _p1 = 370
        if _p1 == 370:
            _p1 = 430
            continue
        if _p1 == 380:
            _p1 = 390
        if _p1 == 390:
            IDID_[oIDID] = -3
            C_DDEBD1[226] = -1
            _p1 = 430
            continue
        if _p1 == 400:
            dstod(_NEQ, _Y, _YH, _NEQ, _YH1, _EWT, _SAVF, _ACOR, _WM, _IWM, _DF, _DJAC, _RPAR, _IPAR)
            C_DDEBD1[239] = -2
            INTOUT_[oINTOUT] = True
            if C_DDEBD1[240] == 0:
                _p1 = 270
                continue
            if C_DDEBD1[240] != -1:
                IDID_[oIDID] = -6
                C_DDEBD1[226] = -1
            else:
                IDID_[oIDID] = -7
                C_DDEBD1[226] = -1
            _p1 = 430
        if _p1 == 430:
            for L in range(1, NEQ + 1):
                Y_[oY+L] = YH_[oYH+L+s1YH]
                YPOUT_[oYPOUT+L] = YH_[oYH+L+2*s1YH]/C_DDEBD1[212]
            T_[oT] = C_DDEBD1[216]
            C_DDEBD1[0] = T_[oT]
            INTOUT_[oINTOUT] = False
            return
        break
