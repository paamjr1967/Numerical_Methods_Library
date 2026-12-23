from .._rt import _imod, _io, _pad, _pow, _sign, sqrt
from .defehl import defehl
from .hstart import hstart
from .hvnrm import hvnrm
from .r1mach import r1mach
from .xermsg import xermsg

REMIN = 1e-12
MXSTEP = 500
MXKOP = 100

def derkfs(_F, _NEQ, _T, _Y, _TOUT, _INFO, _RTOL, _ATOL, _IDID, _H, _TOLFAC, _YP, _F1, _F2, _F3, _F4, _F5, _YS, _TOLD, _DTSIGN, _U26, _RER, _INIT, _KSTEPS, _KOP, _IQUIT, _STIFF, _NONSTF, _NTSTEP, _NSTIFS, _RPAR, _IPAR):
    """Subsidiary to DERKF"""
    NEQ = _NEQ[0][_NEQ[1]]
    T_, oT = _T
    TOUT = _TOUT[0][_TOUT[1]]
    IDID_, oIDID = _IDID
    H_, oH = _H
    TOLFAC_, oTOLFAC = _TOLFAC
    TOLD_, oTOLD = _TOLD
    DTSIGN_, oDTSIGN = _DTSIGN
    U26_, oU26 = _U26
    RER_, oRER = _RER
    INIT_, oINIT = _INIT
    KSTEPS_, oKSTEPS = _KSTEPS
    KOP_, oKOP = _KOP
    IQUIT_, oIQUIT = _IQUIT
    STIFF_, oSTIFF = _STIFF
    NONSTF_, oNONSTF = _NONSTF
    NTSTEP_, oNTSTEP = _NTSTEP
    NSTIFS_, oNSTIFS = _NSTIFS
    A_ = [0.0]
    HFAILD = OUTPUT = False
    XERN1 = '        '
    XERN3 = XERN4 = '                '
    U = BIG = UTE = DY = TOL = DT = ET = HMIN = EEOET = ESTIFF = YAVG = EE = 0.0
    ES = ESTTOL = S = 0.0
    NRTOLP = NATOLP = K = KTOL = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    INFO_, oINFO_ = _INFO
    oINFO = oINFO_ - 1
    RTOL_, oRTOL_ = _RTOL
    oRTOL = oRTOL_ - 1
    ATOL_, oATOL_ = _ATOL
    oATOL = oATOL_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    F1_, oF1_ = _F1
    oF1 = oF1_ - 1
    F2_, oF2_ = _F2
    oF2 = oF2_ - 1
    F3_, oF3_ = _F3
    oF3 = oF3_ - 1
    F4_, oF4_ = _F4
    oF4 = oF4_ - 1
    F5_, oF5_ = _F5
    oF5 = oF5_ - 1
    YS_, oYS_ = _YS
    oYS = oYS_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if INFO_[oINFO+1] == 0:
                U = r1mach(([4], 0))
                U26_[oU26] = 26.0*U
                RER_[oRER] = 2.0*U + REMIN
                IQUIT_[oIQUIT] = 0
                INIT_[oINIT] = 0
                KOP_[oKOP] = 0
                KSTEPS_[oKSTEPS] = 0
                STIFF_[oSTIFF] = False
                NONSTF_[oNONSTF] = False
                NTSTEP_[oNTSTEP] = 0
                NSTIFS_[oNSTIFS] = 0
                INFO_[oINFO+1] = 1
            if INFO_[oINFO+1] != 0 and INFO_[oINFO+1] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+1]]), 8)
                xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, INFO(1) MUST BE SET TO 0 ' + 'FOR THE START OF A NEW PROBLEM, AND MUST BE SET TO 1 ' + 'FOLLOWING AN INTERRUPTED TASK.  YOU ARE ATTEMPTING TO ' + 'CONTINUE THE INTEGRATION ILLEGALLY BY CALLING THE CODE ' + 'WITH  INFO(1) = ' + XERN1], 0), ([3], 0), ([1], 0))
                IDID_[oIDID] = -33
            if INFO_[oINFO+2] != 0 and INFO_[oINFO+2] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+2]]), 8)
                xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, INFO(2) MUST BE 0 OR 1 INDICATING SCALAR ' + 'AND VECTOR ERROR TOLERANCES, RESPECTIVELY.  YOU HAVE ' + 'CALLED THE CODE WITH INFO(2) = ' + XERN1], 0), ([4], 0), ([1], 0))
                IDID_[oIDID] = -33
            if INFO_[oINFO+3] != 0 and INFO_[oINFO+3] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [INFO_[oINFO+3]]), 8)
                xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, INFO(3) MUST BE 0 OR 1 INDICATING THE ' + 'OR INTERMEDIATE-OUTPUT MODE OF INTEGRATION, ' + 'RESPECTIVELY.  YOU HAVE CALLED THE CODE ' + 'WITH  INFO(3) = ' + XERN1], 0), ([5], 0), ([1], 0))
                IDID_[oIDID] = -33
            if NEQ < 1:
                XERN1 = _pad(_io.sformat('(I8)', [NEQ]), 8)
                xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, THE NUMBER OF EQUATIONS NEQ MUST BE A ' + 'POSITIVE INTEGER.  YOU HAVE CALLED THE ' + 'CODE WITH NEQ = ' + XERN1], 0), ([6], 0), ([1], 0))
                IDID_[oIDID] = -33
            NRTOLP = 0
            NATOLP = 0
            for K in range(1, NEQ + 1):
                if NRTOLP == 0 and RTOL_[oRTOL+K] < 0.0:
                    XERN1 = _pad(_io.sformat('(I8)', [K]), 8)
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [RTOL_[oRTOL+K]]), 16)
                    xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, THE RELATIVE ERROR ' + 'TOLERANCES RTOL MUST BE NON-NEGATIVE.  YOU HAVE ' + 'CALLED THE CODE WITH  RTOL(' + XERN1 + ') = ' + XERN3 + '.  IN THE CASE OF VECTOR ERROR TOLERANCES, ' + 'NO FURTHER CHECKING OF RTOL COMPONENTS IS DONE.'], 0), ([7], 0), ([1], 0))
                    IDID_[oIDID] = -33
                    NRTOLP = 1
                if NATOLP == 0 and ATOL_[oATOL+K] < 0.0:
                    XERN1 = _pad(_io.sformat('(I8)', [K]), 8)
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [ATOL_[oATOL+K]]), 16)
                    xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, THE ABSOLUTE ERROR ' + 'TOLERANCES ATOL MUST BE NON-NEGATIVE.  YOU HAVE ' + 'CALLED THE CODE WITH  ATOL(' + XERN1 + ') = ' + XERN3 + '.  IN THE CASE OF VECTOR ERROR TOLERANCES, ' + 'NO FURTHER CHECKING OF ATOL COMPONENTS IS DONE.'], 0), ([8], 0), ([1], 0))
                    IDID_[oIDID] = -33
                    NATOLP = 1
                if INFO_[oINFO+2] == 0:
                    _p1 = 20
                    _j = 20
                    break
                if NATOLP > 0 and NRTOLP > 0:
                    _p1 = 20
                    _j = 20
                    break
            if _j:
                _j = 0; continue
            _p1 = 20
        if _p1 == 20:
            if INIT_[oINIT] != 0:
                if T_[oT] == TOUT:
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [T_[oT]]), 16)
                    xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, YOU HAVE CALLED THE ' + 'CODE WITH  T = TOUT = ' + XERN3 + '$$THIS IS NOT ' + 'ALLOWED ON CONTINUATION CALLS.'], 0), ([9], 0), ([1], 0))
                    IDID_[oIDID] = -33
                if T_[oT] != TOLD_[oTOLD]:
                    XERN3 = _pad(_io.sformat('(1PE15.6)', [TOLD_[oTOLD]]), 16)
                    XERN4 = _pad(_io.sformat('(1PE15.6)', [T_[oT]]), 16)
                    xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, YOU HAVE CHANGED THE ' + 'VALUE OF T FROM ' + XERN3 + ' TO ' + XERN4 + '$$THIS IS NOT ALLOWED ON CONTINUATION CALLS.'], 0), ([10], 0), ([1], 0))
                    IDID_[oIDID] = -33
                if INIT_[oINIT] != 1:
                    if DTSIGN_[oDTSIGN]*(TOUT - T_[oT]) < 0.0:
                        XERN3 = _pad(_io.sformat('(1PE15.6)', [TOUT]), 16)
                        xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, BY CALLING THE CODE ' + 'WITH TOUT = ' + XERN3 + ' YOU ARE ATTEMPTING ' + 'TO CHANGE THE DIRECTION OF INTEGRATION.$$THIS IS ' + 'NOT ALLOWED WITHOUT RESTARTING.'], 0), ([11], 0), ([1], 0))
                        IDID_[oIDID] = -33
            if IDID_[oIDID] == -33:
                if IQUIT_[oIQUIT] != -33:
                    IQUIT_[oIQUIT] = -33
                    _p1 = 909
                    continue
                else:
                    xermsg((['SLATEC'], 0), (['DERKFS'], 0), (['IN DERKF, INVALID INPUT WAS ' + 'DETECTED ON SUCCESSIVE ENTRIES.  IT IS IMPOSSIBLE ' + 'TO PROCEED BECAUSE YOU HAVE NOT CORRECTED THE ' + 'PROBLEM, SO EXECUTION IS BEING TERMINATED.'], 0), ([12], 0), ([2], 0))
                    return
            for K in range(1, NEQ + 1):
                if not RTOL_[oRTOL+K] + ATOL_[oATOL+K] > 0.0:
                    RTOL_[oRTOL+K] = RER_[oRER]
                    IDID_[oIDID] = -2
                if INFO_[oINFO+2] == 0:
                    _p1 = 55
                    _j = 55
                    break
            if _j:
                _j = 0; continue
            _p1 = 55
        if _p1 == 55:
            if IDID_[oIDID] == -2:
                TOLFAC_[oTOLFAC] = 1.0
            else:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if INIT_[oINIT] != 0:
                            if INIT_[oINIT] == 1:
                                _p2 = 70
                                continue
                            _p2 = 80
                            continue
                        INIT_[oINIT] = 1
                        A_[0] = T_[oT]
                        _F((A_, 0), _Y, _YP, _RPAR, _IPAR)
                        if T_[oT] == TOUT:
                            _p2 = 666
                            continue
                        _p2 = 70
                    if _p2 == 70:
                        INIT_[oINIT] = 2
                        DTSIGN_[oDTSIGN] = _sign(1.0, TOUT - T_[oT])
                        U = r1mach(([4], 0))
                        BIG = sqrt(r1mach(([2], 0)))
                        UTE = _pow(U, 0.375)
                        DY = UTE*hvnrm(_Y, _NEQ)
                        if DY == 0.0:
                            DY = UTE
                        KTOL = 1
                        for K in range(1, NEQ + 1):
                            if INFO_[oINFO+2] == 1:
                                KTOL = K
                            TOL = RTOL_[oRTOL+KTOL]*abs(Y_[oY+K]) + ATOL_[oATOL+KTOL]
                            if TOL == 0.0:
                                TOL = DY*RTOL_[oRTOL+KTOL]
                            F1_[oF1+K] = TOL
                        hstart(_F, _NEQ, _T, _TOUT, _Y, _YP, _F1, ([4], 0), ([U], 0), ([BIG], 0), _F2, _F3, _F4, _F5, _RPAR, _IPAR, _H)
                        _p2 = 80
                    if _p2 == 80:
                        DT = TOUT - T_[oT]
                        H_[oH] = _sign(H_[oH], DT)
                        OUTPUT = False
                        if abs(H_[oH]) >= 2.0*abs(DT):
                            KOP_[oKOP] = KOP_[oKOP] + 1
                        if not KOP_[oKOP] <= MXKOP:
                            IDID_[oIDID] = -5
                            KOP_[oKOP] = 0
                            _p1 = 909
                            _j = 909
                            break
                        if not abs(DT) > U26_[oU26]*abs(T_[oT]):
                            for K in range(1, NEQ + 1):
                                Y_[oY+K] = Y_[oY+K] + DT*YP_[oYP+K]
                            A_[0] = TOUT
                            _F((A_, 0), _Y, _YP, _RPAR, _IPAR)
                            KSTEPS_[oKSTEPS] = KSTEPS_[oKSTEPS] + 1
                        else:
                            while True:
                                _p3 = 0
                                while True:
                                    if _p3 == 0:
                                        HFAILD = False
                                        TOLFAC_[oTOLFAC] = 0.0
                                        KTOL = 1
                                        for K in range(1, NEQ + 1):
                                            if INFO_[oINFO+2] == 1:
                                                KTOL = K
                                            ET = RTOL_[oRTOL+KTOL]*abs(Y_[oY+K]) + ATOL_[oATOL+KTOL]
                                            if not ET > 0.0:
                                                TOLFAC_[oTOLFAC] = max(TOLFAC_[oTOLFAC], RER_[oRER]/RTOL_[oRTOL+KTOL])
                                            else:
                                                TOLFAC_[oTOLFAC] = max(TOLFAC_[oTOLFAC], abs(Y_[oY+K])*(RER_[oRER]/ET))
                                        if not TOLFAC_[oTOLFAC] <= 1.0:
                                            TOLFAC_[oTOLFAC] = 2.0*TOLFAC_[oTOLFAC]
                                            IDID_[oIDID] = -2
                                            _p1 = 909
                                            _j = 909
                                            break
                                        HMIN = U26_[oU26]*abs(T_[oT])
                                        DT = TOUT - T_[oT]
                                        if not abs(DT) >= 2.0*abs(H_[oH]):
                                            if not abs(DT) > abs(H_[oH])/0.9:
                                                OUTPUT = True
                                                H_[oH] = DT
                                                _p3 = 200
                                                continue
                                            H_[oH] = 0.5*DT
                                        _p3 = 200
                                    if _p3 == 200:
                                        if not KSTEPS_[oKSTEPS] <= MXSTEP:
                                            IDID_[oIDID] = -1
                                            KSTEPS_[oKSTEPS] = 0
                                            if not STIFF_[oSTIFF]:
                                                _p1 = 909
                                                _j = 909
                                                break
                                            IDID_[oIDID] = -4
                                            STIFF_[oSTIFF] = False
                                            NONSTF_[oNONSTF] = False
                                            NTSTEP_[oNTSTEP] = 0
                                            NSTIFS_[oNSTIFS] = 0
                                            _p1 = 909
                                            _j = 909
                                            break
                                        defehl(_F, _NEQ, _T, _Y, _H, _YP, _F1, _F2, _F3, _F4, _F5, _YS, _RPAR, _IPAR)
                                        KSTEPS_[oKSTEPS] = KSTEPS_[oKSTEPS] + 1
                                        EEOET = 0.0
                                        ESTIFF = 0.0
                                        KTOL = 1
                                        for K in range(1, NEQ + 1):
                                            YAVG = 0.5*(abs(Y_[oY+K]) + abs(YS_[oYS+K]))
                                            if INFO_[oINFO+2] == 1:
                                                KTOL = K
                                            ET = RTOL_[oRTOL+KTOL]*YAVG + ATOL_[oATOL+KTOL]
                                            if not ET > 0.0:
                                                IDID_[oIDID] = -3
                                                _p1 = 909
                                                _j = 909
                                                break
                                            EE = abs(-(2090.0*YP_[oYP+K]) + (21970.0*F3_[oF3+K] - 15048.0*F4_[oF4+K]) + (22528.0*F2_[oF2+K] - 27360.0*F5_[oF5+K]))
                                            if not (STIFF_[oSTIFF] or NONSTF_[oNONSTF]):
                                                ES = abs(H_[oH]*(0.055455*YP_[oYP+K] - 0.035493*F1_[oF1+K] - 0.036571*F2_[oF2+K] + 0.023107*F3_[oF3+K] - 0.009515*F4_[oF4+K] + 0.003017*F5_[oF5+K]))
                                                ESTIFF = max(ESTIFF, ES/ET)
                                            EEOET = max(EEOET, EE/ET)
                                        if _j: break
                                        ESTTOL = abs(H_[oH])*EEOET/752400.0
                                        if not ESTTOL <= 1.0:
                                            if not abs(H_[oH]) > HMIN:
                                                TOLFAC_[oTOLFAC] = 1.69*ESTTOL
                                                IDID_[oIDID] = -2
                                                _p1 = 909
                                                _j = 909
                                                break
                                            HFAILD = True
                                            OUTPUT = False
                                            S = 0.1
                                            if ESTTOL < 59049.0:
                                                S = 0.9/_pow(ESTTOL, 0.2)
                                            H_[oH] = _sign(max(S*abs(H_[oH]), HMIN), H_[oH])
                                            _p3 = 200
                                            continue
                                        T_[oT] = T_[oT] + H_[oH]
                                        for K in range(1, NEQ + 1):
                                            Y_[oY+K] = YS_[oYS+K]
                                        A_[0] = T_[oT]
                                        _F((A_, 0), _Y, _YP, _RPAR, _IPAR)
                                        S = 5.0
                                        if ESTTOL > 0.0001889568:
                                            S = 0.9/_pow(ESTTOL, 0.2)
                                        if HFAILD:
                                            S = min(S, 1.0)
                                        H_[oH] = _sign(max(S*abs(H_[oH]), HMIN), H_[oH])
                                        if not STIFF_[oSTIFF]:
                                            NTSTEP_[oNTSTEP] = _imod(NTSTEP_[oNTSTEP] + 1, 50)
                                            if NTSTEP_[oNTSTEP] == 1:
                                                NONSTF_[oNONSTF] = False
                                            if NONSTF_[oNONSTF]:
                                                _p3 = 600
                                                continue
                                            if not ESTIFF > 1.0:
                                                NSTIFS_[oNSTIFS] = NSTIFS_[oNSTIFS] + 1
                                                if NSTIFS_[oNSTIFS] == 25:
                                                    STIFF_[oSTIFF] = True
                                                _p3 = 600
                                                continue
                                            if NTSTEP_[oNTSTEP] - NSTIFS_[oNSTIFS] <= 25:
                                                _p3 = 600
                                                continue
                                            NONSTF_[oNONSTF] = True
                                            NSTIFS_[oNSTIFS] = 0
                                        _p3 = 600
                                    if _p3 == 600:
                                        if OUTPUT:
                                            _p2 = 666
                                            _j = 666
                                            break
                                        if INFO_[oINFO+3] == 0:
                                            _j = 100
                                            break
                                    break
                                if _j in (100,):
                                    _j = 0; continue
                                if _j: break
                                break
                            if _j in (666,):
                                _j = 0; continue
                            if _j: break
                            IDID_[oIDID] = 1
                            TOLD_[oTOLD] = T_[oT]
                            return
                        _p2 = 666
                    if _p2 == 666:
                        IDID_[oIDID] = 2
                        T_[oT] = TOUT
                        TOLD_[oTOLD] = T_[oT]
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 909
        if _p1 == 909:
            INFO_[oINFO+1] = -1
            TOLD_[oTOLD] = T_[oT]
            if IDID_[oIDID] != -2:
                return
            RTOL_[oRTOL+1] = TOLFAC_[oTOLFAC]*RTOL_[oRTOL+1]
            ATOL_[oATOL+1] = TOLFAC_[oTOLFAC]*ATOL_[oATOL+1]
            if INFO_[oINFO+2] == 0:
                return
            for K in range(2, NEQ + 1):
                RTOL_[oRTOL+K] = TOLFAC_[oTOLFAC]*RTOL_[oRTOL+K]
                ATOL_[oATOL+K] = TOLFAC_[oTOLFAC]*ATOL_[oATOL+K]
            return
        break
