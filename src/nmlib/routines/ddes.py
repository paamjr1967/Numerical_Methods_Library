from .._rt import _io, _pad, _sign
from .d1mach import d1mach
from .dintp import dintp
from .dsteps import dsteps
from .xermsg import xermsg

MAXNUM = 500

def ddes(_DF, _NEQ, _T, _Y, _TOUT, _INFO, _RTOL, _ATOL, _IDID, _YPOUT, _YP, _YY, _WT, _P, _PHI, _ALPHA, _BETA, _PSI, _V, _W, _SIG, _G, _GI, _H, _EPS, _X, _XOLD, _HOLD, _TOLD, _DELSGN, _TSTOP, _TWOU, _FOURU, _START, _PHASE1, _NORND, _STIFF, _INTOUT, _NS, _KORD, _KOLD, _INIT, _KSTEPS, _KLE4, _IQUIT, _KPREV, _IVC, _IV, _KGI, _RPAR, _IPAR):
    """Subsidiary to DDEABM"""
    NEQ = _NEQ[0][_NEQ[1]]
    T_, oT = _T
    TOUT_, oTOUT = _TOUT
    IDID_, oIDID = _IDID
    H_, oH = _H
    EPS_, oEPS = _EPS
    X_, oX = _X
    XOLD_, oXOLD = _XOLD
    HOLD_, oHOLD = _HOLD
    TOLD_, oTOLD = _TOLD
    DELSGN_, oDELSGN = _DELSGN
    TSTOP = _TSTOP[0][_TSTOP[1]]
    TWOU_, oTWOU = _TWOU
    FOURU_, oFOURU = _FOURU
    START_, oSTART = _START
    PHASE1_, oPHASE1 = _PHASE1
    NORND_, oNORND = _NORND
    STIFF_, oSTIFF = _STIFF
    INTOUT_, oINTOUT = _INTOUT
    NS_, oNS = _NS
    KORD_, oKORD = _KORD
    KOLD_, oKOLD = _KOLD
    INIT_, oINIT = _INIT
    KSTEPS_, oKSTEPS = _KSTEPS
    KLE4_, oKLE4 = _KLE4
    IQUIT_, oIQUIT = _IQUIT
    KPREV_, oKPREV = _KPREV
    IVC_, oIVC = _IVC
    KGI_, oKGI = _KGI
    A_ = [0.0]
    CRASH_ = [False]
    K = L = LTOL = NATOLP = NRTOLP = 0
    ABSDEL = DEL = DT = HA = U = 0.0
    XERN1 = '        '
    XERN3 = XERN4 = '                '
    Y_, oY_ = _Y
    oY = oY_ - 1
    INFO_, oINFO_ = _INFO
    oINFO = oINFO_ - 1
    RTOL_, oRTOL_ = _RTOL
    oRTOL = oRTOL_ - 1
    ATOL_, oATOL_ = _ATOL
    oATOL = oATOL_ - 1
    YPOUT_, oYPOUT_ = _YPOUT
    oYPOUT = oYPOUT_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    YY_, oYY_ = _YY
    oYY = oYY_ - 1
    WT_, oWT_ = _WT
    oWT = oWT_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    PHI_, oPHI_ = _PHI
    s1PHI = NEQ
    oPHI = oPHI_ - s1PHI - 1
    ALPHA_, oALPHA_ = _ALPHA
    oALPHA = oALPHA_ - 1
    BETA_, oBETA_ = _BETA
    oBETA = oBETA_ - 1
    PSI_, oPSI_ = _PSI
    oPSI = oPSI_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    SIG_, oSIG_ = _SIG
    oSIG = oSIG_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    GI_, oGI_ = _GI
    oGI = oGI_ - 1
    IV_, oIV_ = _IV
    oIV = oIV_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if INFO_[oINFO+1] == 0:
                U = d1mach(([4], 0))
                TWOU_[oTWOU] = 2.0*U
                FOURU_[oFOURU] = 4.0*U
                IQUIT_[oIQUIT] = 0
                INIT_[oINIT] = 0
                KSTEPS_[oKSTEPS] = 0
                INTOUT_[oINTOUT] = False
                STIFF_[oSTIFF] = False
                KLE4_[oKLE4] = 0
                START_[oSTART] = True
                PHASE1_[oPHASE1] = True
                NORND_[oNORND] = True
                INFO_[oINFO+1] = 1
            if INFO_[oINFO+1] != 0 and INFO_[oINFO+1] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+1]]), 8)
                xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, INFO(1) MUST BE ' + 'SET TO 0 FOR THE START OF A NEW PROBLEM, AND MUST BE ' + 'SET TO 1 FOLLOWING AN INTERRUPTED TASK.  YOU ARE ' + 'ATTEMPTING TO CONTINUE THE INTEGRATION ILLEGALLY BY ' + 'CALLING THE CODE WITH INFO(1) = ' + XERN1], 0), ([3], 0), ([1], 0))
                IDID_[oIDID] = -33
            if INFO_[oINFO+2] != 0 and INFO_[oINFO+2] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+2]]), 8)
                xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, INFO(2) MUST BE ' + '0 OR 1 INDICATING SCALAR AND VECTOR ERROR TOLERANCES, ' + 'RESPECTIVELY.  YOU HAVE CALLED THE CODE WITH INFO(2) = ' + XERN1], 0), ([4], 0), ([1], 0))
                IDID_[oIDID] = -33
            if INFO_[oINFO+3] != 0 and INFO_[oINFO+3] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+3]]), 8)
                xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, INFO(3) MUST BE ' + '0 OR 1 INDICATING THE INTERVAL OR INTERMEDIATE-OUTPUT ' + 'MODE OF INTEGRATION, RESPECTIVELY.  YOU HAVE CALLED ' + 'THE CODE WITH  INFO(3) = ' + XERN1], 0), ([5], 0), ([1], 0))
                IDID_[oIDID] = -33
            if INFO_[oINFO+4] != 0 and INFO_[oINFO+4] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+4]]), 8)
                xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, INFO(4) MUST BE ' + '0 OR 1 INDICATING WHETHER OR NOT THE INTEGRATION ' + 'INTERVAL IS TO BE RESTRICTED BY A POINT TSTOP.  YOU ' + 'HAVE CALLED THE CODE WITH INFO(4) = ' + XERN1], 0), ([14], 0), ([1], 0))
                IDID_[oIDID] = -33
            if NEQ < 1:
                XERN1 = _pad(_io.sformat('(I8)', [NEQ]), 8)
                xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM,  THE NUMBER OF ' + 'EQUATIONS NEQ MUST BE A POSITIVE INTEGER.  YOU HAVE ' + 'CALLED THE CODE WITH  NEQ = ' + XERN1], 0), ([6], 0), ([1], 0))
                IDID_[oIDID] = -33
            NRTOLP = 0
            NATOLP = 0
            for K in range(1, NEQ + 1):
                if NRTOLP == 0 and RTOL_[oRTOL+K] < 0.0:
                    XERN1 = _pad(_io.sformat('(I8)', [K]), 8)
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [RTOL_[oRTOL+K]]), 16)
                    xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, THE RELATIVE ' + 'ERROR TOLERANCES RTOL MUST BE NON-NEGATIVE.  YOU ' + 'HAVE CALLED THE CODE WITH  RTOL(' + XERN1 + ') = ' + XERN3 + '.  IN THE CASE OF VECTOR ERROR TOLERANCES, ' + 'NO FURTHER CHECKING OF RTOL COMPONENTS IS DONE.'], 0), ([7], 0), ([1], 0))
                    IDID_[oIDID] = -33
                    NRTOLP = 1
                if NATOLP == 0 and ATOL_[oATOL+K] < 0.0:
                    XERN1 = _pad(_io.sformat('(I8)', [K]), 8)
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [ATOL_[oATOL+K]]), 16)
                    xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, THE ABSOLUTE ' + 'ERROR TOLERANCES ATOL MUST BE NON-NEGATIVE.  YOU ' + 'HAVE CALLED THE CODE WITH  ATOL(' + XERN1 + ') = ' + XERN3 + '.  IN THE CASE OF VECTOR ERROR TOLERANCES, ' + 'NO FURTHER CHECKING OF ATOL COMPONENTS IS DONE.'], 0), ([8], 0), ([1], 0))
                    IDID_[oIDID] = -33
                    NATOLP = 1
                if INFO_[oINFO+2] == 0:
                    _p1 = 100
                    _j = 100
                    break
                if NATOLP > 0 and NRTOLP > 0:
                    _p1 = 100
                    _j = 100
                    break
            if _j:
                _j = 0; continue
            _p1 = 100
        if _p1 == 100:
            if INFO_[oINFO+4] == 1:
                if _sign(1.0, TOUT_[oTOUT] - T_[oT]) != _sign(1.0, TSTOP - T_[oT]) or abs(TOUT_[oTOUT] - T_[oT]) > abs(TSTOP - T_[oT]):
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [TOUT_[oTOUT]]), 16)
                    XERN4 = _pad(_io.sformat('(1PE15.6)', [TSTOP]), 16)
                    xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, YOU HAVE ' + 'CALLED THE CODE WITH  TOUT = ' + XERN3 + ' BUT ' + 'YOU HAVE ALSO TOLD THE CODE (INFO(4) = 1) NOT TO ' + 'INTEGRATE PAST THE POINT TSTOP = ' + XERN4 + ' THESE INSTRUCTIONS CONFLICT.'], 0), ([14], 0), ([1], 0))
                    IDID_[oIDID] = -33
            if INIT_[oINIT] != 0:
                if T_[oT] == TOUT_[oTOUT]:
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [T_[oT]]), 16)
                    xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, YOU HAVE ' + 'CALLED THE CODE WITH  T = TOUT = ' + XERN3 + '$$THIS IS NOT ALLOWED ON CONTINUATION CALLS.'], 0), ([9], 0), ([1], 0))
                    IDID_[oIDID] = -33
                if T_[oT] != TOLD_[oTOLD]:
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [TOLD_[oTOLD]]), 16)
                    XERN4 = _pad(_io.sformat('(1PE15.6)', [T_[oT]]), 16)
                    xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, YOU HAVE ' + 'CHANGED THE VALUE OF T FROM ' + XERN3 + ' TO ' + XERN4 + '  THIS IS NOT ALLOWED ON CONTINUATION CALLS.'], 0), ([10], 0), ([1], 0))
                    IDID_[oIDID] = -33
                if INIT_[oINIT] != 1:
                    if DELSGN_[oDELSGN]*(TOUT_[oTOUT] - T_[oT]) < 0.0:
                        XERN3 = _pad(_io.sformat('(1PE15.6)', [TOUT_[oTOUT]]), 16)
                        xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, BY ' + 'CALLING THE CODE WITH TOUT = ' + XERN3 + ' YOU ARE ATTEMPTING TO CHANGE THE DIRECTION OF ' + 'INTEGRATION.$$THIS IS NOT ALLOWED WITHOUT ' + 'RESTARTING.'], 0), ([11], 0), ([1], 0))
                        IDID_[oIDID] = -33
            if IDID_[oIDID] == -33:
                if IQUIT_[oIQUIT] != -33:
                    IQUIT_[oIQUIT] = -33
                    INFO_[oINFO+1] = -1
                else:
                    xermsg((['SLATEC'], 0), (['DDES'], 0), (['IN DDEABM, INVALID ' + 'INPUT WAS DETECTED ON SUCCESSIVE ENTRIES.  IT IS ' + 'IMPOSSIBLE TO PROCEED BECAUSE YOU HAVE NOT ' + 'CORRECTED THE PROBLEM, SO EXECUTION IS BEING ' + 'TERMINATED.'], 0), ([12], 0), ([2], 0))
                return
            for K in range(1, NEQ + 1):
                if not RTOL_[oRTOL+K] + ATOL_[oATOL+K] > 0.0:
                    RTOL_[oRTOL+K] = FOURU_[oFOURU]
                    IDID_[oIDID] = -2
                if INFO_[oINFO+2] == 0:
                    _p1 = 190
                    _j = 190
                    break
            if _j:
                _j = 0; continue
            _p1 = 190
        if _p1 == 190:
            if IDID_[oIDID] == -2:
                INFO_[oINFO+1] = -1
                return
            if INIT_[oINIT] != 0:
                if INIT_[oINIT] == 1:
                    _p1 = 220
                    continue
                _p1 = 240
                continue
            INIT_[oINIT] = 1
            A_[0] = T_[oT]
            _DF((A_, 0), _Y, _YP, _RPAR, _IPAR)
            if T_[oT] == TOUT_[oTOUT]:
                IDID_[oIDID] = 2
                for L in range(1, NEQ + 1):
                    YPOUT_[oYPOUT+L] = YP_[oYP+L]
                TOLD_[oTOLD] = T_[oT]
                return
            _p1 = 220
        if _p1 == 220:
            INIT_[oINIT] = 2
            X_[oX] = T_[oT]
            for L in range(1, NEQ + 1):
                YY_[oYY+L] = Y_[oY+L]
            DELSGN_[oDELSGN] = _sign(1.0, TOUT_[oTOUT] - T_[oT])
            H_[oH] = _sign(max(FOURU_[oFOURU]*abs(X_[oX]), abs(TOUT_[oTOUT] - X_[oX])), TOUT_[oTOUT] - X_[oX])
            _p1 = 240
        if _p1 == 240:
            DEL = TOUT_[oTOUT] - T_[oT]
            ABSDEL = abs(DEL)
            while True:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if not abs(X_[oX] - T_[oT]) < ABSDEL:
                            dintp(_X, _YY, _TOUT, _Y, _YPOUT, _NEQ, _KOLD, _PHI, _IVC, _IV, _KGI, _GI, _ALPHA, _G, _W, _XOLD, _P)
                            IDID_[oIDID] = 3
                            if X_[oX] != TOUT_[oTOUT]:
                                T_[oT] = TOUT_[oTOUT]
                                TOLD_[oTOLD] = T_[oT]
                                return
                            IDID_[oIDID] = 2
                            INTOUT_[oINTOUT] = False
                            T_[oT] = TOUT_[oTOUT]
                            TOLD_[oTOLD] = T_[oT]
                            return
                        if INFO_[oINFO+4] == 1:
                            if abs(TSTOP - X_[oX]) >= FOURU_[oFOURU]*abs(X_[oX]):
                                _p2 = 280
                                continue
                            DT = TOUT_[oTOUT] - X_[oX]
                            for L in range(1, NEQ + 1):
                                Y_[oY+L] = YY_[oYY+L] + DT*YP_[oYP+L]
                            _DF(_TOUT, _Y, _YPOUT, _RPAR, _IPAR)
                            IDID_[oIDID] = 3
                            T_[oT] = TOUT_[oTOUT]
                            TOLD_[oTOLD] = T_[oT]
                            return
                        _p2 = 280
                    if _p2 == 280:
                        if not (INFO_[oINFO+3] == 0 or not INTOUT_[oINTOUT]):
                            IDID_[oIDID] = 1
                            for L in range(1, NEQ + 1):
                                Y_[oY+L] = YY_[oYY+L]
                                YPOUT_[oYPOUT+L] = YP_[oYP+L]
                            T_[oT] = X_[oX]
                            TOLD_[oTOLD] = T_[oT]
                            INTOUT_[oINTOUT] = False
                            return
                        if not KSTEPS_[oKSTEPS] <= MAXNUM:
                            IDID_[oIDID] = -1
                            KSTEPS_[oKSTEPS] = 0
                            if STIFF_[oSTIFF]:
                                IDID_[oIDID] = -4
                                STIFF_[oSTIFF] = False
                                KLE4_[oKLE4] = 0
                            for L in range(1, NEQ + 1):
                                Y_[oY+L] = YY_[oYY+L]
                                YPOUT_[oYPOUT+L] = YP_[oYP+L]
                            T_[oT] = X_[oX]
                            TOLD_[oTOLD] = T_[oT]
                            INFO_[oINFO+1] = -1
                            INTOUT_[oINTOUT] = False
                            return
                        HA = abs(H_[oH])
                        if INFO_[oINFO+4] == 1:
                            HA = min(HA, abs(TSTOP - X_[oX]))
                        H_[oH] = _sign(HA, H_[oH])
                        EPS_[oEPS] = 1.0
                        LTOL = 1
                        for L in range(1, NEQ + 1):
                            if INFO_[oINFO+2] == 1:
                                LTOL = L
                            WT_[oWT+L] = RTOL_[oRTOL+LTOL]*abs(YY_[oYY+L]) + ATOL_[oATOL+LTOL]
                            if WT_[oWT+L] <= 0.0:
                                IDID_[oIDID] = -3
                                for L in range(1, NEQ + 1):
                                    Y_[oY+L] = YY_[oYY+L]
                                    YPOUT_[oYPOUT+L] = YP_[oYP+L]
                                T_[oT] = X_[oX]
                                TOLD_[oTOLD] = T_[oT]
                                INFO_[oINFO+1] = -1
                                INTOUT_[oINTOUT] = False
                                return
                        dsteps(_DF, _NEQ, _YY, _X, _H, _EPS, _WT, _START, _HOLD, _KORD, _KOLD, (CRASH_, 0), _PHI, _P, _YP, _PSI, _ALPHA, _BETA, _SIG, _V, _W, _G, _PHASE1, _NS, _NORND, _KSTEPS, _TWOU, _FOURU, _XOLD, _KPREV, _IVC, _IV, _KGI, _GI, _RPAR, _IPAR)
                        if CRASH_[0]:
                            IDID_[oIDID] = -2
                            RTOL_[oRTOL+1] = EPS_[oEPS]*RTOL_[oRTOL+1]
                            ATOL_[oATOL+1] = EPS_[oEPS]*ATOL_[oATOL+1]
                            if INFO_[oINFO+2] != 0:
                                for L in range(2, NEQ + 1):
                                    RTOL_[oRTOL+L] = EPS_[oEPS]*RTOL_[oRTOL+L]
                                    ATOL_[oATOL+L] = EPS_[oEPS]*ATOL_[oATOL+L]
                            for L in range(1, NEQ + 1):
                                Y_[oY+L] = YY_[oYY+L]
                                YPOUT_[oYPOUT+L] = YP_[oYP+L]
                            T_[oT] = X_[oX]
                            TOLD_[oTOLD] = T_[oT]
                            INFO_[oINFO+1] = -1
                            INTOUT_[oINTOUT] = False
                            return
                        KLE4_[oKLE4] = KLE4_[oKLE4] + 1
                        if KOLD_[oKOLD] > 4:
                            KLE4_[oKLE4] = 0
                        if KLE4_[oKLE4] >= 50:
                            STIFF_[oSTIFF] = True
                        INTOUT_[oINTOUT] = True
                        _j = 250
                        break
                    break
                if _j:
                    _j = 0; continue
                break
        break
