from .._rt import _pow
from .ddajac import ddajac
from .ddanrm import ddanrm
from .ddaslv import ddaslv
from .ddatrp import ddatrp

MAXIT = 4
XRATE = 0.25

def ddastp(_X, _Y, _YPRIME, _NEQ, _RES, _JAC, _H, _WT, _JSTART, _IDID, _RPAR, _IPAR, _PHI, _DELTA, _E, _WM, _IWM, _ALPHA, _BETA, _GAMMA, _PSI, _SIGMA, _CJ, _CJOLD, _HOLD, _S, _HMIN, _UROUND, _IPHASE, _JCALC, _K, _KOLD, _NS, _NONNEG, _NTEMP):
    """Perform one step of the DDASSL integration."""
    X_, oX = _X
    NEQ = _NEQ[0][_NEQ[1]]
    H_, oH = _H
    JSTART_, oJSTART = _JSTART
    IDID_, oIDID = _IDID
    CJ_, oCJ = _CJ
    CJOLD_, oCJOLD = _CJOLD
    HOLD_, oHOLD = _HOLD
    S_, oS = _S
    HMIN = _HMIN[0][_HMIN[1]]
    UROUND = _UROUND[0][_UROUND[1]]
    IPHASE_, oIPHASE = _IPHASE
    JCALC_, oJCALC = _JCALC
    K_, oK = _K
    KOLD_, oKOLD = _KOLD
    NS_, oNS = _NS
    NONNEG = _NONNEG[0][_NONNEG[1]]
    NTEMP = _NTEMP[0][_NTEMP[1]]
    IER_ = [0]
    IRES_ = [0]
    I = J = J1 = KDIFF = KM1 = KNEW = KP1 = KP2 = M = NCF = NEF = NSF = 0
    NSP1 = 0
    ALPHA0 = ALPHAS = CJLAST = CK = DELNRM = ENORM = ERK = ERKM1 = ERKM2 = ERKP1 = ERR = EST = 0.0
    HNEW = OLDNRM = PNORM = R = RATE = TEMP1 = TEMP2 = TERK = TERKM1 = TERKM2 = TERKP1 = XOLD = 0.0
    CONVGD = False
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
    WT_, oWT_ = _WT
    oWT = oWT_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    PHI_, oPHI_ = _PHI
    s1PHI = NEQ
    oPHI = oPHI_ - s1PHI - 1
    DELTA_, oDELTA_ = _DELTA
    oDELTA = oDELTA_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    WM_, oWM_ = _WM
    oWM = oWM_ - 1
    IWM_, oIWM_ = _IWM
    oIWM = oIWM_ - 1
    ALPHA_, oALPHA_ = _ALPHA
    oALPHA = oALPHA_ - 1
    BETA_, oBETA_ = _BETA
    oBETA = oBETA_ - 1
    GAMMA_, oGAMMA_ = _GAMMA
    oGAMMA = oGAMMA_ - 1
    PSI_, oPSI_ = _PSI
    oPSI = oPSI_ - 1
    SIGMA_, oSIGMA_ = _SIGMA
    oSIGMA = oSIGMA_ - 1
    _j = 0
    IDID_[oIDID] = 1
    XOLD = X_[oX]
    NCF = 0
    NSF = 0
    NEF = 0
    if JSTART_[oJSTART] == 0:
        IWM_[oIWM+14] = 0
        IWM_[oIWM+15] = 0
        K_[oK] = 1
        KOLD_[oKOLD] = 0
        HOLD_[oHOLD] = 0.0
        JSTART_[oJSTART] = 1
        PSI_[oPSI+1] = H_[oH]
        CJOLD_[oCJOLD] = 1.0/H_[oH]
        CJ_[oCJ] = CJOLD_[oCJOLD]
        S_[oS] = 100.0
        JCALC_[oJCALC] = -1
        DELNRM = 1.0
        IPHASE_[oIPHASE] = 0
        NS_[oNS] = 0
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                KP1 = K_[oK] + 1
                KP2 = K_[oK] + 2
                KM1 = K_[oK] - 1
                XOLD = X_[oX]
                if H_[oH] != HOLD_[oHOLD] or K_[oK] != KOLD_[oKOLD]:
                    NS_[oNS] = 0
                NS_[oNS] = min(NS_[oNS] + 1, KOLD_[oKOLD] + 2)
                NSP1 = NS_[oNS] + 1
                if not KP1 < NS_[oNS]:
                    BETA_[oBETA+1] = 1.0
                    ALPHA_[oALPHA+1] = 1.0
                    TEMP1 = H_[oH]
                    GAMMA_[oGAMMA+1] = 0.0
                    SIGMA_[oSIGMA+1] = 1.0
                    for I in range(2, KP1 + 1):
                        TEMP2 = PSI_[oPSI+I-1]
                        PSI_[oPSI+I-1] = TEMP1
                        BETA_[oBETA+I] = BETA_[oBETA+I-1]*PSI_[oPSI+I-1]/TEMP2
                        TEMP1 = TEMP2 + H_[oH]
                        ALPHA_[oALPHA+I] = H_[oH]/TEMP1
                        SIGMA_[oSIGMA+I] = (I - 1)*SIGMA_[oSIGMA+I-1]*ALPHA_[oALPHA+I]
                        GAMMA_[oGAMMA+I] = GAMMA_[oGAMMA+I-1] + ALPHA_[oALPHA+I-1]/H_[oH]
                    PSI_[oPSI+KP1] = TEMP1
                ALPHAS = 0.0
                ALPHA0 = 0.0
                for I in range(1, K_[oK] + 1):
                    ALPHAS = ALPHAS - 1.0/I
                    ALPHA0 = ALPHA0 - ALPHA_[oALPHA+I]
                CJLAST = CJ_[oCJ]
                CJ_[oCJ] = -(ALPHAS/H_[oH])
                CK = abs(ALPHA_[oALPHA+KP1] + ALPHAS - ALPHA0)
                CK = max(CK, ALPHA_[oALPHA+KP1])
                TEMP1 = (1.0 - XRATE)/(1.0 + XRATE)
                TEMP2 = 1.0/TEMP1
                if CJ_[oCJ]/CJOLD_[oCJOLD] < TEMP1 or CJ_[oCJ]/CJOLD_[oCJOLD] > TEMP2:
                    JCALC_[oJCALC] = -1
                if CJ_[oCJ] != CJLAST:
                    S_[oS] = 100.0
                if not KP1 < NSP1:
                    _r2 = range(NSP1, KP1 + 1)
                    for J in _r2:
                        for I in range(1, NEQ + 1):
                            PHI_[oPHI+I+J*s1PHI] = BETA_[oBETA+J]*PHI_[oPHI+I+J*s1PHI]
                    else: J = _r2.start + len(_r2)*_r2.step
                X_[oX] = X_[oX] + H_[oH]
                while True:
                    for I in range(1, NEQ + 1):
                        Y_[oY+I] = PHI_[oPHI+I+s1PHI]
                        YPRIME_[oYPRIME+I] = 0.0
                    _r3 = range(2, KP1 + 1)
                    for J in _r3:
                        for I in range(1, NEQ + 1):
                            Y_[oY+I] = Y_[oY+I] + PHI_[oPHI+I+J*s1PHI]
                            YPRIME_[oYPRIME+I] = YPRIME_[oYPRIME+I] + GAMMA_[oGAMMA+J]*PHI_[oPHI+I+J*s1PHI]
                    else: J = _r3.start + len(_r3)*_r3.step
                    PNORM = ddanrm(_NEQ, _Y, _WT, _RPAR, _IPAR)
                    CONVGD = True
                    M = 0
                    IWM_[oIWM+12] = IWM_[oIWM+12] + 1
                    IRES_[0] = 0
                    _RES(_X, _Y, _YPRIME, _DELTA, (IRES_, 0), _RPAR, _IPAR)
                    if not IRES_[0] < 0:
                        _p4 = 0
                        while True:
                            if _p4 == 0:
                                if JCALC_[oJCALC] == -1:
                                    IWM_[oIWM+13] = IWM_[oIWM+13] + 1
                                    JCALC_[oJCALC] = 0
                                    ddajac(_NEQ, _X, _Y, _YPRIME, _DELTA, _CJ, _H, (IER_, 0), _WT, _E, _WM, _IWM, _RES, (IRES_, 0), _UROUND, _JAC, _RPAR, _IPAR, _NTEMP)
                                    CJOLD_[oCJOLD] = CJ_[oCJ]
                                    S_[oS] = 100.0
                                    if IRES_[0] < 0:
                                        _p1 = 380
                                        _j = 380
                                        break
                                    if IER_[0] != 0:
                                        _p1 = 380
                                        _j = 380
                                        break
                                    NSF = 0
                                for I in range(1, NEQ + 1):
                                    E_[oE+I] = 0.0
                                while True:
                                    TEMP1 = 2.0/(1.0 + CJ_[oCJ]/CJOLD_[oCJOLD])
                                    for I in range(1, NEQ + 1):
                                        DELTA_[oDELTA+I] = DELTA_[oDELTA+I]*TEMP1
                                    ddaslv(_NEQ, _DELTA, _WM, _IWM)
                                    for I in range(1, NEQ + 1):
                                        Y_[oY+I] = Y_[oY+I] - DELTA_[oDELTA+I]
                                        E_[oE+I] = E_[oE+I] - DELTA_[oDELTA+I]
                                        YPRIME_[oYPRIME+I] = YPRIME_[oYPRIME+I] - CJ_[oCJ]*DELTA_[oDELTA+I]
                                    DELNRM = ddanrm(_NEQ, _DELTA, _WT, _RPAR, _IPAR)
                                    if not DELNRM <= 100.0*UROUND*PNORM:
                                        _p5 = 0
                                        while True:
                                            if _p5 == 0:
                                                if not M > 0:
                                                    OLDNRM = DELNRM
                                                else:
                                                    RATE = _pow(DELNRM/OLDNRM, 1.0/M)
                                                    if RATE > 0.9:
                                                        _p5 = 370
                                                        continue
                                                    S_[oS] = RATE/(1.0 - RATE)
                                                if S_[oS]*DELNRM <= 0.33:
                                                    _p4 = 375
                                                    _j = 375
                                                    break
                                                M = M + 1
                                                if not M >= MAXIT:
                                                    IWM_[oIWM+12] = IWM_[oIWM+12] + 1
                                                    IRES_[0] = 0
                                                    _RES(_X, _Y, _YPRIME, _DELTA, (IRES_, 0), _RPAR, _IPAR)
                                                    if IRES_[0] < 0:
                                                        _p1 = 380
                                                        _j = 380
                                                        break
                                                    _j = 350
                                                    break
                                                _p5 = 370
                                            if _p5 == 370:
                                                if JCALC_[oJCALC] == 0:
                                                    _p1 = 380
                                                    _j = 380
                                                    break
                                                JCALC_[oJCALC] = -1
                                                _j = 300
                                                break
                                            break
                                        if _j in (350,):
                                            _j = 0; continue
                                        if _j: break
                                    break
                                if _j in (375,):
                                    _j = 0; continue
                                if _j: break
                                _p4 = 375
                            if _p4 == 375:
                                if NONNEG == 0:
                                    _p1 = 390
                                    _j = 390
                                    break
                                for I in range(1, NEQ + 1):
                                    DELTA_[oDELTA+I] = min(Y_[oY+I], 0.0)
                                DELNRM = ddanrm(_NEQ, _DELTA, _WT, _RPAR, _IPAR)
                                if DELNRM > 0.33:
                                    _p1 = 380
                                    _j = 380
                                    break
                                for I in range(1, NEQ + 1):
                                    E_[oE+I] = E_[oE+I] - DELTA_[oDELTA+I]
                                _p1 = 390
                                _j = 390
                                break
                            break
                        if _j in (300,):
                            _j = 0; continue
                        if _j: break
                    break
                if _j:
                    _j = 0; continue
                _p1 = 380
            if _p1 == 380:
                CONVGD = False
                _p1 = 390
            if _p1 == 390:
                JCALC_[oJCALC] = 1
                if CONVGD:
                    _p6 = 0
                    while True:
                        if _p6 == 0:
                            ENORM = ddanrm(_NEQ, _E, _WT, _RPAR, _IPAR)
                            ERK = SIGMA_[oSIGMA+K_[oK]+1]*ENORM
                            TERK = (K_[oK] + 1)*ERK
                            EST = ERK
                            KNEW = K_[oK]
                            if K_[oK] != 1:
                                _p7 = 0
                                while True:
                                    if _p7 == 0:
                                        for I in range(1, NEQ + 1):
                                            DELTA_[oDELTA+I] = PHI_[oPHI+I+KP1*s1PHI] + E_[oE+I]
                                        ERKM1 = SIGMA_[oSIGMA+K_[oK]]*ddanrm(_NEQ, _DELTA, _WT, _RPAR, _IPAR)
                                        TERKM1 = K_[oK]*ERKM1
                                        if not K_[oK] > 2:
                                            if TERKM1 <= 0.5*TERK:
                                                _p7 = 420
                                                continue
                                            _p6 = 430
                                            _j = 430
                                            break
                                        for I in range(1, NEQ + 1):
                                            DELTA_[oDELTA+I] = PHI_[oPHI+I+K_[oK]*s1PHI] + DELTA_[oDELTA+I]
                                        ERKM2 = SIGMA_[oSIGMA+K_[oK]-1]*ddanrm(_NEQ, _DELTA, _WT, _RPAR, _IPAR)
                                        TERKM2 = (K_[oK] - 1)*ERKM2
                                        if max(TERKM1, TERKM2) > TERK:
                                            _p6 = 430
                                            _j = 430
                                            break
                                        _p7 = 420
                                    if _p7 == 420:
                                        KNEW = K_[oK] - 1
                                        EST = ERKM1
                                    break
                                if _j:
                                    _j = 0; continue
                            _p6 = 430
                        if _p6 == 430:
                            ERR = CK*ENORM
                            if ERR > 1.0:
                                _p1 = 600
                                _j = 600
                                break
                            IDID_[oIDID] = 1
                            IWM_[oIWM+11] = IWM_[oIWM+11] + 1
                            KDIFF = K_[oK] - KOLD_[oKOLD]
                            KOLD_[oKOLD] = K_[oK]
                            HOLD_[oHOLD] = H_[oH]
                            if KNEW == KM1 or K_[oK] == IWM_[oIWM+3]:
                                IPHASE_[oIPHASE] = 1
                            if IPHASE_[oIPHASE] != 0:
                                _p8 = 0
                                while True:
                                    if _p8 == 0:
                                        if KNEW != KM1:
                                            if K_[oK] == IWM_[oIWM+3]:
                                                _p6 = 550
                                                _j = 550
                                                break
                                            if KP1 >= NS_[oNS] or KDIFF == 1:
                                                _p6 = 550
                                                _j = 550
                                                break
                                            for I in range(1, NEQ + 1):
                                                DELTA_[oDELTA+I] = E_[oE+I] - PHI_[oPHI+I+KP2*s1PHI]
                                            ERKP1 = 1.0/(K_[oK] + 2)*ddanrm(_NEQ, _DELTA, _WT, _RPAR, _IPAR)
                                            TERKP1 = (K_[oK] + 2)*ERKP1
                                            if not K_[oK] > 1:
                                                if TERKP1 >= 0.5*TERK:
                                                    _p6 = 550
                                                    _j = 550
                                                    break
                                            else:
                                                if TERKM1 <= min(TERK, TERKP1):
                                                    _p8 = 540
                                                    continue
                                                if TERKP1 >= TERK or K_[oK] == IWM_[oIWM+3]:
                                                    _p6 = 550
                                                    _j = 550
                                                    break
                                            K_[oK] = KP1
                                            EST = ERKP1
                                            _p6 = 550
                                            _j = 550
                                            break
                                        _p8 = 540
                                    if _p8 == 540:
                                        K_[oK] = KM1
                                        EST = ERKM1
                                    break
                                if _j:
                                    _j = 0; continue
                            else:
                                K_[oK] = KP1
                                HNEW = H_[oH]*2.0
                                H_[oH] = HNEW
                                _p6 = 575
                                continue
                            _p6 = 550
                        if _p6 == 550:
                            HNEW = H_[oH]
                            TEMP2 = float(K_[oK] + 1)
                            R = _pow(2.0*EST + 0.0001, -(1.0/TEMP2))
                            if not R < 2.0:
                                HNEW = 2.0*H_[oH]
                            else:
                                if R > 1.0:
                                    _p6 = 560
                                    continue
                                R = max(0.5, min(0.9, R))
                                HNEW = H_[oH]*R
                            _p6 = 560
                        if _p6 == 560:
                            H_[oH] = HNEW
                            _p6 = 575
                        if _p6 == 575:
                            if KOLD_[oKOLD] != IWM_[oIWM+3]:
                                for I in range(1, NEQ + 1):
                                    PHI_[oPHI+I+KP2*s1PHI] = E_[oE+I]
                            for I in range(1, NEQ + 1):
                                PHI_[oPHI+I+KP1*s1PHI] = PHI_[oPHI+I+KP1*s1PHI] + E_[oE+I]
                            for J1 in range(2, KP1 + 1):
                                J = KP1 - J1 + 1
                                for I in range(1, NEQ + 1):
                                    PHI_[oPHI+I+J*s1PHI] = PHI_[oPHI+I+J*s1PHI] + PHI_[oPHI+I+(J + 1)*s1PHI]
                            return
                        break
                    if _j:
                        _j = 0; continue
                _p1 = 600
            if _p1 == 600:
                IPHASE_[oIPHASE] = 1
                X_[oX] = XOLD
                if not KP1 < NSP1:
                    _r9 = range(NSP1, KP1 + 1)
                    for J in _r9:
                        TEMP1 = 1.0/BETA_[oBETA+J]
                        for I in range(1, NEQ + 1):
                            PHI_[oPHI+I+J*s1PHI] = TEMP1*PHI_[oPHI+I+J*s1PHI]
                    else: J = _r9.start + len(_r9)*_r9.step
                for I in range(2, KP1 + 1):
                    PSI_[oPSI+I-1] = PSI_[oPSI+I] - H_[oH]
                if not CONVGD:
                    IWM_[oIWM+15] = IWM_[oIWM+15] + 1
                    if IER_[0] != 0:
                        NSF = NSF + 1
                        R = 0.25
                        H_[oH] = H_[oH]*R
                        if NSF < 3 and abs(H_[oH]) >= HMIN:
                            _p1 = 690
                            continue
                        IDID_[oIDID] = -8
                        ddatrp(_X, _X, _Y, _YPRIME, _NEQ, _K, _PHI, _PSI)
                        return
                    if not IRES_[0] > -2:
                        IDID_[oIDID] = -11
                        ddatrp(_X, _X, _Y, _YPRIME, _NEQ, _K, _PHI, _PSI)
                        return
                    NCF = NCF + 1
                    R = 0.25
                    H_[oH] = H_[oH]*R
                    if NCF < 10 and abs(H_[oH]) >= HMIN:
                        _p1 = 690
                        continue
                    IDID_[oIDID] = -7
                    if IRES_[0] < 0:
                        IDID_[oIDID] = -10
                    if NEF >= 3:
                        IDID_[oIDID] = -9
                    ddatrp(_X, _X, _Y, _YPRIME, _NEQ, _K, _PHI, _PSI)
                    return
                NEF = NEF + 1
                IWM_[oIWM+14] = IWM_[oIWM+14] + 1
                if not NEF > 1:
                    K_[oK] = KNEW
                    TEMP2 = float(K_[oK] + 1)
                    R = 0.9*_pow(2.0*EST + 0.0001, -(1.0/TEMP2))
                    R = max(0.25, min(0.9, R))
                    H_[oH] = H_[oH]*R
                    if abs(H_[oH]) >= HMIN:
                        _p1 = 690
                        continue
                    IDID_[oIDID] = -6
                    ddatrp(_X, _X, _Y, _YPRIME, _NEQ, _K, _PHI, _PSI)
                    return
                if not NEF > 2:
                    K_[oK] = KNEW
                    H_[oH] = 0.25*H_[oH]
                    if abs(H_[oH]) >= HMIN:
                        _p1 = 690
                        continue
                    IDID_[oIDID] = -6
                    ddatrp(_X, _X, _Y, _YPRIME, _NEQ, _K, _PHI, _PSI)
                    return
                K_[oK] = 1
                H_[oH] = 0.25*H_[oH]
                if not abs(H_[oH]) >= HMIN:
                    IDID_[oIDID] = -6
                    ddatrp(_X, _X, _Y, _YPRIME, _NEQ, _K, _PHI, _PSI)
                    return
                _p1 = 690
            if _p1 == 690:
                _j = 200
                break
            break
        if _j:
            _j = 0; continue
        break
