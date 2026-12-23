from .._rt import _idiv, _io, _pad, _sign
from .d1mach import d1mach
from .ddaini import ddaini
from .ddanrm import ddanrm
from .ddastp import ddastp
from .ddatrp import ddatrp
from .ddawts import ddawts
from .xermsg import xermsg

def ddassl(_RES, _NEQ, _T, _Y, _YPRIME, _TOUT, _INFO, _RTOL, _ATOL, _IDID, _RWORK, _LRW, _IWORK, _LIW, _RPAR, _IPAR, _JAC):
    """This code solves a system of differential/algebraic equations of the form G(T,Y,YPRIME) = 0."""
    NEQ = _NEQ[0][_NEQ[1]]
    T_, oT = _T
    TOUT = _TOUT[0][_TOUT[1]]
    IDID_, oIDID = _IDID
    LRW = _LRW[0][_LRW[1]]
    LIW = _LIW[0][_LIW[1]]
    H_ = [0.0]
    HO_ = [0.0]
    TN_ = [0.0]
    I = ITEMP = LENIW = LENPD = LENRW = LE = LPD = LPHI = LWM = LWT = MBAND = MSAVE = 0
    MXORD = NTEMP = NZFLG = 0
    ATOLI = HMAX = HMIN = R = RH = RTOLI = TDIST = TNEXT = TSTOP = UROUND = YPNORM = 0.0
    DONE = False
    XERN1 = XERN2 = '        '
    XERN3 = XERN4 = '                '
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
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
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if INFO_[oINFO+1] == 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        for I in range(2, 12):
                            if INFO_[oINFO+I] != 0 and INFO_[oINFO+I] != 1:
                                _p1 = 701
                                _j = 701
                                break
                        if _j: break
                        if NEQ <= 0:
                            _p1 = 702
                            _j = 702
                            break
                        MXORD = 5
                        if INFO_[oINFO+9] != 0:
                            MXORD = IWORK_[oIWORK+3]
                            if MXORD < 1 or MXORD > 5:
                                _p1 = 703
                                _j = 703
                                break
                        IWORK_[oIWORK+3] = MXORD
                        if INFO_[oINFO+6] == 0:
                            LENPD = NEQ*NEQ
                            LENRW = 40 + (IWORK_[oIWORK+3] + 4)*NEQ + LENPD
                            if INFO_[oINFO+5] == 0:
                                IWORK_[oIWORK+4] = 2
                                _p2 = 60
                                continue
                            IWORK_[oIWORK+4] = 1
                        else:
                            if IWORK_[oIWORK+1] < 0 or IWORK_[oIWORK+1] >= NEQ:
                                _p1 = 717
                                _j = 717
                                break
                            if IWORK_[oIWORK+2] < 0 or IWORK_[oIWORK+2] >= NEQ:
                                _p1 = 718
                                _j = 718
                                break
                            LENPD = (2*IWORK_[oIWORK+1] + IWORK_[oIWORK+2] + 1)*NEQ
                            if INFO_[oINFO+5] == 0:
                                IWORK_[oIWORK+4] = 5
                                MBAND = IWORK_[oIWORK+1] + IWORK_[oIWORK+2] + 1
                                MSAVE = _idiv(NEQ, MBAND) + 1
                                LENRW = 40 + (IWORK_[oIWORK+3] + 4)*NEQ + LENPD + 2*MSAVE
                                _p2 = 60
                                continue
                            IWORK_[oIWORK+4] = 4
                            LENRW = 40 + (IWORK_[oIWORK+3] + 4)*NEQ + LENPD
                        _p2 = 60
                    if _p2 == 60:
                        LENIW = 20 + NEQ
                        IWORK_[oIWORK+16] = LENPD
                        if LRW < LENRW:
                            _p1 = 704
                            _j = 704
                            break
                        if LIW < LENIW:
                            _p1 = 705
                            _j = 705
                            break
                        if TOUT == T_[oT]:
                            _p1 = 719
                            _j = 719
                            break
                        if INFO_[oINFO+7] != 0:
                            HMAX = RWORK_[oRWORK+2]
                            if HMAX <= 0.0:
                                _p1 = 710
                                _j = 710
                                break
                        IWORK_[oIWORK+11] = 0
                        IWORK_[oIWORK+12] = 0
                        IWORK_[oIWORK+13] = 0
                        IWORK_[oIWORK+10] = 0
                        IDID_[oIDID] = 1
                    break
                if _j:
                    _j = 0; continue
            else:
                if INFO_[oINFO+1] != 1:
                    if INFO_[oINFO+1] != -1:
                        _p1 = 701
                        continue
                    XERN1 = _pad(_io.sformat('(I8)', [IDID_[oIDID]]), 8)
                    xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['THE LAST STEP TERMINATED WITH A NEGATIVE VALUE OF IDID = ' + XERN1 + ' AND NO APPROPRIATE ACTION WAS TAKEN.  ' + 'RUN TERMINATED'], 0), ([-998], 0), ([2], 0))
                    return
                IWORK_[oIWORK+10] = IWORK_[oIWORK+11]
            NZFLG = 0
            RTOLI = RTOL_[oRTOL+1]
            ATOLI = ATOL_[oATOL+1]
            for I in range(1, NEQ + 1):
                if INFO_[oINFO+2] == 1:
                    RTOLI = RTOL_[oRTOL+I]
                if INFO_[oINFO+2] == 1:
                    ATOLI = ATOL_[oATOL+I]
                if RTOLI > 0.0 or ATOLI > 0.0:
                    NZFLG = 1
                if RTOLI < 0.0:
                    _p1 = 706
                    _j = 706
                    break
                if ATOLI < 0.0:
                    _p1 = 707
                    _j = 707
                    break
            if _j:
                _j = 0; continue
            if NZFLG == 0:
                _p1 = 708
                continue
            LE = 41 + NEQ
            LWT = LE + NEQ
            LPHI = LWT + NEQ
            LPD = LPHI + (IWORK_[oIWORK+3] + 1)*NEQ
            LWM = LPD
            NTEMP = 1 + IWORK_[oIWORK+16]
            if INFO_[oINFO+1] != 1:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        TN_[0] = T_[oT]
                        IDID_[oIDID] = 1
                        ddawts(_NEQ, (INFO_, oINFO+2), _RTOL, _ATOL, _Y, (RWORK_, oRWORK+LWT), _RPAR, _IPAR)
                        for I in range(1, NEQ + 1):
                            if RWORK_[oRWORK+LWT + I-1] <= 0.0:
                                _p1 = 713
                                _j = 713
                                break
                        if _j: break
                        UROUND = d1mach(([4], 0))
                        RWORK_[oRWORK+9] = UROUND
                        HMIN = 4.0*UROUND*max(abs(T_[oT]), abs(TOUT))
                        TDIST = abs(TOUT - T_[oT])
                        if TDIST < HMIN:
                            _p1 = 714
                            _j = 714
                            break
                        if INFO_[oINFO+8] != 0:
                            HO_[0] = RWORK_[oRWORK+3]
                            if (TOUT - T_[oT])*HO_[0] < 0.0:
                                _p1 = 711
                                _j = 711
                                break
                            if HO_[0] == 0.0:
                                _p1 = 712
                                _j = 712
                                break
                        else:
                            HO_[0] = 0.001*TDIST
                            YPNORM = ddanrm(_NEQ, _YPRIME, (RWORK_, oRWORK+LWT), _RPAR, _IPAR)
                            if YPNORM > 0.5/HO_[0]:
                                HO_[0] = 0.5/YPNORM
                            HO_[0] = _sign(HO_[0], TOUT - T_[oT])
                        if INFO_[oINFO+7] != 0:
                            RH = abs(HO_[0])/RWORK_[oRWORK+2]
                            if RH > 1.0:
                                HO_[0] = HO_[0]/RH
                        if INFO_[oINFO+4] != 0:
                            TSTOP = RWORK_[oRWORK+1]
                            if (TSTOP - T_[oT])*HO_[0] < 0.0:
                                _p1 = 715
                                _j = 715
                                break
                            if (T_[oT] + HO_[0] - TSTOP)*HO_[0] > 0.0:
                                HO_[0] = TSTOP - T_[oT]
                            if (TSTOP - TOUT)*HO_[0] < 0.0:
                                _p1 = 709
                                _j = 709
                                break
                        if INFO_[oINFO+11] != 0:
                            ddaini((TN_, 0), _Y, _YPRIME, _NEQ, _RES, _JAC, (HO_, 0), (RWORK_, oRWORK+LWT), _IDID, _RPAR, _IPAR, (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+41), (RWORK_, oRWORK+LE), (RWORK_, oRWORK+LWM), (IWORK_, oIWORK+1), ([HMIN], 0), (RWORK_, oRWORK+9), (INFO_, oINFO+10), ([NTEMP], 0))
                            if IDID_[oIDID] < 0:
                                _p3 = 390
                                continue
                        H_[0] = HO_[0]
                        RWORK_[oRWORK+3] = H_[0]
                        ITEMP = LPHI + NEQ
                        for I in range(1, NEQ + 1):
                            RWORK_[oRWORK+LPHI + I-1] = Y_[oY+I]
                            RWORK_[oRWORK+ITEMP + I-1] = H_[0]*YPRIME_[oYPRIME+I]
                        _p3 = 390
                    if _p3 == 390:
                        pass
                    break
                if _j:
                    _j = 0; continue
            else:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        UROUND = RWORK_[oRWORK+9]
                        DONE = False
                        TN_[0] = RWORK_[oRWORK+4]
                        H_[0] = RWORK_[oRWORK+3]
                        if INFO_[oINFO+7] != 0:
                            RH = abs(H_[0])/RWORK_[oRWORK+2]
                            if RH > 1.0:
                                H_[0] = H_[0]/RH
                        if T_[oT] == TOUT:
                            _p1 = 719
                            _j = 719
                            break
                        if (T_[oT] - TOUT)*H_[0] > 0.0:
                            _p1 = 711
                            _j = 711
                            break
                        if INFO_[oINFO+4] != 1:
                            if INFO_[oINFO+3] != 1:
                                if (TN_[0] - TOUT)*H_[0] < 0.0:
                                    _p4 = 490
                                    continue
                                ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                T_[oT] = TOUT
                                IDID_[oIDID] = 3
                                DONE = True
                                _p4 = 490
                                continue
                            if (TN_[0] - T_[oT])*H_[0] <= 0.0:
                                _p4 = 490
                                continue
                            if not (TN_[0] - TOUT)*H_[0] > 0.0:
                                ddatrp((TN_, 0), (TN_, 0), _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                T_[oT] = TN_[0]
                                IDID_[oIDID] = 1
                                DONE = True
                                _p4 = 490
                                continue
                            ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                            T_[oT] = TOUT
                            IDID_[oIDID] = 3
                            DONE = True
                        else:
                            _p5 = 0
                            while True:
                                if _p5 == 0:
                                    if INFO_[oINFO+3] != 1:
                                        TSTOP = RWORK_[oRWORK+1]
                                        if (TN_[0] - TSTOP)*H_[0] > 0.0:
                                            _p1 = 715
                                            _j = 715
                                            break
                                        if (TSTOP - TOUT)*H_[0] < 0.0:
                                            _p1 = 709
                                            _j = 709
                                            break
                                        if (TN_[0] - TOUT)*H_[0] < 0.0:
                                            _p5 = 450
                                            continue
                                        ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                        T_[oT] = TOUT
                                        IDID_[oIDID] = 3
                                        DONE = True
                                        _p4 = 490
                                        _j = 490
                                        break
                                    TSTOP = RWORK_[oRWORK+1]
                                    if (TN_[0] - TSTOP)*H_[0] > 0.0:
                                        _p1 = 715
                                        _j = 715
                                        break
                                    if (TSTOP - TOUT)*H_[0] < 0.0:
                                        _p1 = 709
                                        _j = 709
                                        break
                                    if not (TN_[0] - T_[oT])*H_[0] <= 0.0:
                                        if not (TN_[0] - TOUT)*H_[0] > 0.0:
                                            ddatrp((TN_, 0), (TN_, 0), _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                            T_[oT] = TN_[0]
                                            IDID_[oIDID] = 1
                                            DONE = True
                                            _p4 = 490
                                            _j = 490
                                            break
                                        ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                        T_[oT] = TOUT
                                        IDID_[oIDID] = 3
                                        DONE = True
                                        _p4 = 490
                                        _j = 490
                                        break
                                    _p5 = 450
                                if _p5 == 450:
                                    if not abs(TN_[0] - TSTOP) > 100.0*UROUND*(abs(TN_[0]) + abs(H_[0])):
                                        ddatrp((TN_, 0), ([TSTOP], 0), _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                        IDID_[oIDID] = 2
                                        T_[oT] = TSTOP
                                        DONE = True
                                        _p4 = 490
                                        _j = 490
                                        break
                                    TNEXT = TN_[0] + H_[0]
                                    if (TNEXT - TSTOP)*H_[0] <= 0.0:
                                        _p4 = 490
                                        _j = 490
                                        break
                                    H_[0] = TSTOP - TN_[0]
                                    RWORK_[oRWORK+3] = H_[0]
                                break
                            if _j in (490,):
                                _j = 0; continue
                            if _j: break
                        _p4 = 490
                    if _p4 == 490:
                        if DONE:
                            _p1 = 580
                            _j = 580
                            break
                    break
                if _j:
                    _j = 0; continue
            while True:
                _p6 = 0
                while True:
                    if _p6 == 0:
                        if IDID_[oIDID] != -12:
                            if not IWORK_[oIWORK+11] - IWORK_[oIWORK+10] < 500:
                                IDID_[oIDID] = -1
                                _p6 = 527
                                continue
                            ddawts(_NEQ, (INFO_, oINFO+2), _RTOL, _ATOL, (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+LWT), _RPAR, _IPAR)
                            for I in range(1, NEQ + 1):
                                if not RWORK_[oRWORK+I + LWT-1] > 0.0:
                                    IDID_[oIDID] = -3
                                    _p6 = 527
                                    _j = 527
                                    break
                            if _j:
                                _j = 0; continue
                            R = ddanrm(_NEQ, (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+LWT), _RPAR, _IPAR)*100.0*UROUND
                            if not R <= 1.0:
                                if INFO_[oINFO+2] != 1:
                                    RTOL_[oRTOL+1] = R*RTOL_[oRTOL+1]
                                    ATOL_[oATOL+1] = R*ATOL_[oATOL+1]
                                    IDID_[oIDID] = -2
                                    _p6 = 527
                                    continue
                                for I in range(1, NEQ + 1):
                                    RTOL_[oRTOL+I] = R*RTOL_[oRTOL+I]
                                    ATOL_[oATOL+I] = R*ATOL_[oATOL+I]
                                IDID_[oIDID] = -2
                                _p6 = 527
                                continue
                            HMIN = 4.0*UROUND*max(abs(TN_[0]), abs(TOUT))
                            if INFO_[oINFO+7] != 0:
                                RH = abs(H_[0])/RWORK_[oRWORK+2]
                                if RH > 1.0:
                                    H_[0] = H_[0]/RH
                            ddastp((TN_, 0), _Y, _YPRIME, _NEQ, _RES, _JAC, (H_, 0), (RWORK_, oRWORK+LWT), (INFO_, oINFO+1), _IDID, _RPAR, _IPAR, (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+41), (RWORK_, oRWORK+LE), (RWORK_, oRWORK+LWM), (IWORK_, oIWORK+1), (RWORK_, oRWORK+11), (RWORK_, oRWORK+17), (RWORK_, oRWORK+23), (RWORK_, oRWORK+29), (RWORK_, oRWORK+35), (RWORK_, oRWORK+5), (RWORK_, oRWORK+6), (RWORK_, oRWORK+7), (RWORK_, oRWORK+8), ([HMIN], 0), (RWORK_, oRWORK+9), (IWORK_, oIWORK+6), (IWORK_, oIWORK+5), (IWORK_, oIWORK+7), (IWORK_, oIWORK+8), (IWORK_, oIWORK+9), (INFO_, oINFO+10), ([NTEMP], 0))
                        _p6 = 527
                    if _p6 == 527:
                        if IDID_[oIDID] < 0:
                            _p1 = 600
                            _j = 600
                            break
                        if INFO_[oINFO+4] == 0:
                            if INFO_[oINFO+3] == 0:
                                if (TN_[0] - TOUT)*H_[0] < 0.0:
                                    _j = 500
                                    break
                                ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                IDID_[oIDID] = 3
                                T_[oT] = TOUT
                                _p1 = 580
                                _j = 580
                                break
                            if not (TN_[0] - TOUT)*H_[0] >= 0.0:
                                T_[oT] = TN_[0]
                                IDID_[oIDID] = 1
                                _p1 = 580
                                _j = 580
                                break
                            ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                            IDID_[oIDID] = 3
                            T_[oT] = TOUT
                        else:
                            if INFO_[oINFO+3] == 0:
                                if not (TN_[0] - TOUT)*H_[0] < 0.0:
                                    ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                    T_[oT] = TOUT
                                    IDID_[oIDID] = 3
                                    _p1 = 580
                                    _j = 580
                                    break
                                if not abs(TN_[0] - TSTOP) <= 100.0*UROUND*(abs(TN_[0]) + abs(H_[0])):
                                    TNEXT = TN_[0] + H_[0]
                                    if (TNEXT - TSTOP)*H_[0] <= 0.0:
                                        _j = 500
                                        break
                                    H_[0] = TSTOP - TN_[0]
                                    _j = 500
                                    break
                                ddatrp((TN_, 0), ([TSTOP], 0), _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                IDID_[oIDID] = 2
                                T_[oT] = TSTOP
                                _p1 = 580
                                _j = 580
                                break
                            if not (TN_[0] - TOUT)*H_[0] >= 0.0:
                                if not abs(TN_[0] - TSTOP) <= 100.0*UROUND*(abs(TN_[0]) + abs(H_[0])):
                                    T_[oT] = TN_[0]
                                    IDID_[oIDID] = 1
                                    _p1 = 580
                                    _j = 580
                                    break
                                ddatrp((TN_, 0), ([TSTOP], 0), _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                                IDID_[oIDID] = 2
                                T_[oT] = TSTOP
                                _p1 = 580
                                _j = 580
                                break
                            ddatrp((TN_, 0), _TOUT, _Y, _YPRIME, _NEQ, (IWORK_, oIWORK+8), (RWORK_, oRWORK+LPHI), (RWORK_, oRWORK+29))
                            T_[oT] = TOUT
                            IDID_[oIDID] = 3
                    break
                if _j in (500,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 580
        if _p1 == 580:
            RWORK_[oRWORK+4] = TN_[0]
            RWORK_[oRWORK+3] = H_[0]
            return
        if _p1 == 600:
            ITEMP = -IDID_[oIDID]
            _t7 = ITEMP
            if _t7 == 1:
                _p1 = 610
                continue
            if _t7 == 2:
                _p1 = 620
                continue
            if _t7 == 3:
                _p1 = 630
                continue
            if _t7 == 4:
                _p1 = 690
                continue
            if _t7 == 5:
                _p1 = 690
                continue
            if _t7 == 6:
                _p1 = 640
                continue
            if _t7 == 7:
                _p1 = 650
                continue
            if _t7 == 8:
                _p1 = 660
                continue
            if _t7 == 9:
                _p1 = 670
                continue
            if _t7 == 10:
                _p1 = 675
                continue
            if _t7 == 11:
                _p1 = 680
                continue
            if _t7 == 12:
                _p1 = 685
                continue
            _p1 = 610
        if _p1 == 610:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT CURRENT T = ' + XERN3 + ' 500 STEPS TAKEN ON THIS ' + 'CALL BEFORE REACHING TOUT'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 620:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' TOO MUCH ACCURACY REQUESTED FOR ' + 'PRECISION OF MACHINE. RTOL AND ATOL WERE INCREASED TO ' + 'APPROPRIATE VALUES'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 630:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' SOME ELEMENT OF WT HAS BECOME .LE. ' + '0.0'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 640:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [H_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' AND STEPSIZE H = ' + XERN4 + ' THE ERROR TEST FAILED REPEATEDLY OR WITH ABS(H)=HMIN'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 650:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [H_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' AND STEPSIZE H = ' + XERN4 + ' THE CORRECTOR FAILED TO CONVERGE REPEATEDLY OR WITH ' + 'ABS(H)=HMIN'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 660:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [H_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' AND STEPSIZE H = ' + XERN4 + ' THE ITERATION MATRIX IS SINGULAR'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 670:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [H_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' AND STEPSIZE H = ' + XERN4 + ' THE CORRECTOR COULD NOT CONVERGE.  ALSO, THE ERROR TEST ' + 'FAILED REPEATEDLY.'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 675:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [H_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' AND STEPSIZE H = ' + XERN4 + ' THE CORRECTOR COULD NOT CONVERGE BECAUSE IRES WAS EQUAL ' + 'TO MINUS ONE'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 680:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [H_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' AND STEPSIZE H = ' + XERN4 + ' IRES WAS EQUAL TO MINUS TWO'], 0), _IDID, ([1], 0))
            _p1 = 690
            continue
        if _p1 == 685:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TN_[0]]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [HO_[0]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['AT T = ' + XERN3 + ' AND STEPSIZE H = ' + XERN4 + ' THE INITIAL YPRIME COULD NOT BE COMPUTED'], 0), _IDID, ([1], 0))
            _p1 = 690
        if _p1 == 690:
            INFO_[oINFO+1] = -1
            T_[oT] = TN_[0]
            RWORK_[oRWORK+4] = TN_[0]
            RWORK_[oRWORK+3] = H_[0]
            return
        if _p1 == 701:
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['SOME ELEMENT OF INFO VECTOR IS NOT ZERO OR ONE'], 0), ([1], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 702:
            XERN1 = _pad(_io.sformat('(I8)', [NEQ]), 8)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['NEQ = ' + XERN1 + ' .LE. 0'], 0), ([2], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 703:
            XERN1 = _pad(_io.sformat('(I8)', [MXORD]), 8)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['MAXORD = ' + XERN1 + ' NOT IN RANGE'], 0), ([3], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 704:
            XERN1 = _pad(_io.sformat('(I8)', [LENRW]), 8)
            XERN2 = _pad(_io.sformat('(I8)', [LRW]), 8)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['RWORK LENGTH NEEDED, LENRW = ' + XERN1 + ', EXCEEDS LRW = ' + XERN2], 0), ([4], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 705:
            XERN1 = _pad(_io.sformat('(I8)', [LENIW]), 8)
            XERN2 = _pad(_io.sformat('(I8)', [LIW]), 8)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['IWORK LENGTH NEEDED, LENIW = ' + XERN1 + ', EXCEEDS LIW = ' + XERN2], 0), ([5], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 706:
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['SOME ELEMENT OF RTOL IS .LT. 0'], 0), ([6], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 707:
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['SOME ELEMENT OF ATOL IS .LT. 0'], 0), ([7], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 708:
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['ALL ELEMENTS OF RTOL AND ATOL ARE ZERO'], 0), ([8], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 709:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TSTOP]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [TOUT]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['INFO(4) = 1 AND TSTOP = ' + XERN3 + ' BEHIND TOUT = ' + XERN4], 0), ([9], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 710:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [HMAX]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['HMAX = ' + XERN3 + ' .LT. 0.0'], 0), ([10], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 711:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TOUT]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [T_[oT]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['TOUT = ' + XERN3 + ' BEHIND T = ' + XERN4], 0), ([11], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 712:
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['INFO(8)=1 AND H0=0.0'], 0), ([12], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 713:
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['SOME ELEMENT OF WT IS .LE. 0.0'], 0), ([13], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 714:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TOUT]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [T_[oT]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['TOUT = ' + XERN3 + ' TOO CLOSE TO T = ' + XERN4 + ' TO START INTEGRATION'], 0), ([14], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 715:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TSTOP]), 16)
            XERN4 = _pad(_io.sformat('(1P,D15.6)', [T_[oT]]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['INFO(4)=1 AND TSTOP = ' + XERN3 + ' BEHIND T = ' + XERN4], 0), ([15], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 717:
            XERN1 = _pad(_io.sformat('(I8)', [IWORK_[oIWORK+1]]), 8)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['ML = ' + XERN1 + ' ILLEGAL.  EITHER .LT. 0 OR .GT. NEQ'], 0), ([17], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 718:
            XERN1 = _pad(_io.sformat('(I8)', [IWORK_[oIWORK+2]]), 8)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['MU = ' + XERN1 + ' ILLEGAL.  EITHER .LT. 0 OR .GT. NEQ'], 0), ([18], 0), ([1], 0))
            _p1 = 750
            continue
        if _p1 == 719:
            XERN3 = _pad(_io.sformat('(1P,D15.6)', [TOUT]), 16)
            xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['TOUT = T = ' + XERN3], 0), ([19], 0), ([1], 0))
            _p1 = 750
        if _p1 == 750:
            IDID_[oIDID] = -33
            if INFO_[oINFO+1] == -1:
                xermsg((['SLATEC'], 0), (['DDASSL'], 0), (['REPEATED OCCURRENCES OF ILLEGAL INPUT$$' + 'RUN TERMINATED. APPARENT INFINITE LOOP'], 0), ([-999], 0), ([2], 0))
            INFO_[oINFO+1] = -1
            return
        break
