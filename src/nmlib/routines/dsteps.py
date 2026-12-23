from .._rt import _pow, _sign, sqrt
from .d1mach import d1mach
from .dhstrt import dhstrt

GSTR = [0.5, 0.0833, 0.0417, 0.0264, 0.0188, 0.0143, 0.0114, 0.00936, 0.00789, 0.00679, 0.00592, 0.00524, 
    0.00468]
TWO = [2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0, 4096.0, 8192.0]

def dsteps(_DF, _NEQN, _Y, _X, _H, _EPS, _WT, _START, _HOLD, _K, _KOLD, _CRASH, _PHI, _P, _YP, _PSI, _ALPHA, _BETA, _SIG, _V, _W, _G, _PHASE1, _NS, _NORND, _KSTEPS, _TWOU, _FOURU, _XOLD, _KPREV, _IVC, _IV, _KGI, _GI, _RPAR, _IPAR):
    """Integrate a system of first order ordinary differential equations one step."""
    NEQN = _NEQN[0][_NEQN[1]]
    X_, oX = _X
    H_, oH = _H
    EPS_, oEPS = _EPS
    START_, oSTART = _START
    HOLD_, oHOLD = _HOLD
    K_, oK = _K
    KOLD_, oKOLD = _KOLD
    CRASH_, oCRASH = _CRASH
    PHASE1_, oPHASE1 = _PHASE1
    NS_, oNS = _NS
    NORND_, oNORND = _NORND
    KSTEPS_, oKSTEPS = _KSTEPS
    TWOU = _TWOU[0][_TWOU[1]]
    FOURU = _FOURU[0][_FOURU[1]]
    XOLD_, oXOLD = _XOLD
    KPREV_, oKPREV = _KPREV
    IVC_, oIVC = _IVC
    KGI_, oKGI = _KGI
    I = IFAIL = IM1 = IP1 = IQ = J = KM1 = KM2 = KNEW = KP1 = KP2 = L = 0
    LIMIT1 = LIMIT2 = NSM2 = NSP1 = NSP2 = JV = 0
    ABSH = BIG = ERK = ERKM1 = ERKM2 = ERKP1 = ERR = HNEW = P5EPS = R = REALI = REALNS = 0.0
    RHO = ROUND = TAU = TEMP1 = TEMP2 = TEMP3 = TEMP4 = TEMP5 = TEMP6 = U = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    WT_, oWT_ = _WT
    oWT = oWT_ - 1
    PHI_, oPHI_ = _PHI
    s1PHI = NEQN
    oPHI = oPHI_ - s1PHI - 1
    P_, oP_ = _P
    oP = oP_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    PSI_, oPSI_ = _PSI
    oPSI = oPSI_ - 1
    ALPHA_, oALPHA_ = _ALPHA
    oALPHA = oALPHA_ - 1
    BETA_, oBETA_ = _BETA
    oBETA = oBETA_ - 1
    SIG_, oSIG_ = _SIG
    oSIG = oSIG_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    IV_, oIV_ = _IV
    oIV = oIV_ - 1
    GI_, oGI_ = _GI
    oGI = oGI_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            CRASH_[oCRASH] = True
            if not abs(H_[oH]) >= FOURU*abs(X_[oX]):
                H_[oH] = _sign(FOURU*abs(X_[oX]), H_[oH])
                return
            P5EPS = 0.5*EPS_[oEPS]
            ROUND = 0.0
            for L in range(1, NEQN + 1):
                ROUND = ROUND + (Y_[oY+L]/WT_[oWT+L])**2
            ROUND = TWOU*sqrt(ROUND)
            if not P5EPS >= ROUND:
                EPS_[oEPS] = 2.0*ROUND*(1.0 + FOURU)
                return
            CRASH_[oCRASH] = False
            G_[oG+1] = 1.0
            G_[oG+2] = 0.5
            SIG_[oSIG+1] = 1.0
            if START_[oSTART]:
                for L in range(1, NEQN + 1):
                    PHI_[oPHI+L+s1PHI] = YP_[oYP+L]
                    PHI_[oPHI+L+2*s1PHI] = 0.0
                U = d1mach(([4], 0))
                BIG = sqrt(d1mach(([2], 0)))
                dhstrt(_DF, _NEQN, _X, ([X_[oX] + H_[oH]], 0), _Y, _YP, _WT, ([1], 0), ([U], 0), ([BIG], 0), (PHI_, oPHI+3*s1PHI+1), (PHI_, oPHI+4*s1PHI+1), (PHI_, oPHI+5*s1PHI+1), (PHI_, oPHI+6*s1PHI+1), _RPAR, _IPAR, _H)
                HOLD_[oHOLD] = 0.0
                K_[oK] = 1
                KOLD_[oKOLD] = 0
                KPREV_[oKPREV] = 0
                START_[oSTART] = False
                PHASE1_[oPHASE1] = True
                NORND_[oNORND] = True
                if P5EPS > 100.0*ROUND:
                    _p1 = 99
                    continue
                NORND_[oNORND] = False
                for L in range(1, NEQN + 1):
                    PHI_[oPHI+L+15*s1PHI] = 0.0
            _p1 = 99
        if _p1 == 99:
            IFAIL = 0
            while True:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        KP1 = K_[oK] + 1
                        KP2 = K_[oK] + 2
                        KM1 = K_[oK] - 1
                        KM2 = K_[oK] - 2
                        if H_[oH] != HOLD_[oHOLD]:
                            NS_[oNS] = 0
                        if NS_[oNS] <= KOLD_[oKOLD]:
                            NS_[oNS] = NS_[oNS] + 1
                        NSP1 = NS_[oNS] + 1
                        if not K_[oK] < NS_[oNS]:
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    BETA_[oBETA+NS_[oNS]] = 1.0
                                    REALNS = float(NS_[oNS])
                                    ALPHA_[oALPHA+NS_[oNS]] = 1.0/REALNS
                                    TEMP1 = H_[oH]*REALNS
                                    SIG_[oSIG+NSP1] = 1.0
                                    if not K_[oK] < NSP1:
                                        _r4 = range(NSP1, K_[oK] + 1)
                                        for I in _r4:
                                            IM1 = I - 1
                                            TEMP2 = PSI_[oPSI+IM1]
                                            PSI_[oPSI+IM1] = TEMP1
                                            BETA_[oBETA+I] = BETA_[oBETA+IM1]*PSI_[oPSI+IM1]/TEMP2
                                            TEMP1 = TEMP2 + H_[oH]
                                            ALPHA_[oALPHA+I] = H_[oH]/TEMP1
                                            REALI = float(I)
                                            SIG_[oSIG+I+1] = REALI*ALPHA_[oALPHA+I]*SIG_[oSIG+I]
                                        else: I = _r4.start + len(_r4)*_r4.step
                                    PSI_[oPSI+K_[oK]] = TEMP1
                                    if not NS_[oNS] > 1:
                                        for IQ in range(1, K_[oK] + 1):
                                            TEMP3 = float(IQ*(IQ + 1))
                                            V_[oV+IQ] = 1.0/TEMP3
                                            W_[oW+IQ] = V_[oV+IQ]
                                        IVC_[oIVC] = 0
                                        KGI_[oKGI] = 0
                                        if K_[oK] == 1:
                                            _p3 = 140
                                            continue
                                        KGI_[oKGI] = 1
                                        GI_[oGI+1] = W_[oW+2]
                                    else:
                                        _p5 = 0
                                        while True:
                                            if _p5 == 0:
                                                if not K_[oK] <= KPREV_[oKPREV]:
                                                    _p6 = 0
                                                    while True:
                                                        if _p6 == 0:
                                                            if IVC_[oIVC] != 0:
                                                                JV = KP1 - IV_[oIV+IVC_[oIVC]]
                                                                IVC_[oIVC] = IVC_[oIVC] - 1
                                                            else:
                                                                JV = 1
                                                                TEMP4 = float(K_[oK]*KP1)
                                                                V_[oV+K_[oK]] = 1.0/TEMP4
                                                                W_[oW+K_[oK]] = V_[oV+K_[oK]]
                                                                if K_[oK] != 2:
                                                                    _p6 = 123
                                                                    continue
                                                                KGI_[oKGI] = 1
                                                                GI_[oGI+1] = W_[oW+2]
                                                            _p6 = 123
                                                        if _p6 == 123:
                                                            NSM2 = NS_[oNS] - 2
                                                            if NSM2 < JV:
                                                                _p5 = 130
                                                                _j = 130
                                                                break
                                                            for J in range(JV, NSM2 + 1):
                                                                I = K_[oK] - J
                                                                V_[oV+I] = V_[oV+I] - ALPHA_[oALPHA+J+1]*V_[oV+I+1]
                                                                W_[oW+I] = V_[oV+I]
                                                            if I != 2:
                                                                _p5 = 130
                                                                _j = 130
                                                                break
                                                            KGI_[oKGI] = NS_[oNS] - 1
                                                            GI_[oGI+KGI_[oKGI]] = W_[oW+2]
                                                        break
                                                    if _j:
                                                        _j = 0; continue
                                                _p5 = 130
                                            if _p5 == 130:
                                                LIMIT1 = KP1 - NS_[oNS]
                                                TEMP5 = ALPHA_[oALPHA+NS_[oNS]]
                                                for IQ in range(1, LIMIT1 + 1):
                                                    V_[oV+IQ] = V_[oV+IQ] - TEMP5*V_[oV+IQ+1]
                                                    W_[oW+IQ] = V_[oV+IQ]
                                                G_[oG+NSP1] = W_[oW+1]
                                                if LIMIT1 != 1:
                                                    KGI_[oKGI] = NS_[oNS]
                                                    GI_[oGI+KGI_[oKGI]] = W_[oW+2]
                                                W_[oW+LIMIT1+1] = V_[oV+LIMIT1+1]
                                                if K_[oK] >= KOLD_[oKOLD]:
                                                    _p3 = 140
                                                    _j = 140
                                                    break
                                                IVC_[oIVC] = IVC_[oIVC] + 1
                                                IV_[oIV+IVC_[oIVC]] = LIMIT1 + 2
                                            break
                                        if _j:
                                            _j = 0; continue
                                    _p3 = 140
                                if _p3 == 140:
                                    NSP2 = NS_[oNS] + 2
                                    KPREV_[oKPREV] = K_[oK]
                                    if KP1 < NSP2:
                                        _p2 = 199
                                        _j = 199
                                        break
                                    _r7 = range(NSP2, KP1 + 1)
                                    for I in _r7:
                                        LIMIT2 = KP2 - I
                                        TEMP6 = ALPHA_[oALPHA+I-1]
                                        for IQ in range(1, LIMIT2 + 1):
                                            W_[oW+IQ] = W_[oW+IQ] - TEMP6*W_[oW+IQ+1]
                                        G_[oG+I] = W_[oW+1]
                                    else: I = _r7.start + len(_r7)*_r7.step
                                break
                            if _j:
                                _j = 0; continue
                        _p2 = 199
                    if _p2 == 199:
                        KSTEPS_[oKSTEPS] = KSTEPS_[oKSTEPS] + 1
                        if not K_[oK] < NSP1:
                            _r8 = range(NSP1, K_[oK] + 1)
                            for I in _r8:
                                TEMP1 = BETA_[oBETA+I]
                                for L in range(1, NEQN + 1):
                                    PHI_[oPHI+L+I*s1PHI] = TEMP1*PHI_[oPHI+L+I*s1PHI]
                            else: I = _r8.start + len(_r8)*_r8.step
                        for L in range(1, NEQN + 1):
                            PHI_[oPHI+L+KP2*s1PHI] = PHI_[oPHI+L+KP1*s1PHI]
                            PHI_[oPHI+L+KP1*s1PHI] = 0.0
                            P_[oP+L] = 0.0
                        for J in range(1, K_[oK] + 1):
                            I = KP1 - J
                            IP1 = I + 1
                            TEMP2 = G_[oG+I]
                            for L in range(1, NEQN + 1):
                                P_[oP+L] = P_[oP+L] + TEMP2*PHI_[oPHI+L+I*s1PHI]
                                PHI_[oPHI+L+I*s1PHI] = PHI_[oPHI+L+I*s1PHI] + PHI_[oPHI+L+IP1*s1PHI]
                        if not NORND_[oNORND]:
                            for L in range(1, NEQN + 1):
                                TAU = H_[oH]*P_[oP+L] - PHI_[oPHI+L+15*s1PHI]
                                P_[oP+L] = Y_[oY+L] + TAU
                                PHI_[oPHI+L+16*s1PHI] = P_[oP+L] - Y_[oY+L] - TAU
                        else:
                            for L in range(1, NEQN + 1):
                                P_[oP+L] = Y_[oY+L] + H_[oH]*P_[oP+L]
                        XOLD_[oXOLD] = X_[oX]
                        X_[oX] = X_[oX] + H_[oH]
                        ABSH = abs(H_[oH])
                        _DF(_X, _P, _YP, _RPAR, _IPAR)
                        ERKM2 = 0.0
                        ERKM1 = 0.0
                        ERK = 0.0
                        for L in range(1, NEQN + 1):
                            _p9 = 0
                            while True:
                                if _p9 == 0:
                                    TEMP3 = 1.0/WT_[oWT+L]
                                    TEMP4 = YP_[oYP+L] - PHI_[oPHI+L+s1PHI]
                                    _t10 = KM2
                                    if _t10 < 0:
                                        _p9 = 265
                                        continue
                                    if _t10 == 0:
                                        _p9 = 260
                                        continue
                                    _p9 = 255
                                    continue
                                if _p9 == 255:
                                    ERKM2 = ERKM2 + ((PHI_[oPHI+L+KM1*s1PHI] + TEMP4)*TEMP3)**2
                                    _p9 = 260
                                if _p9 == 260:
                                    ERKM1 = ERKM1 + ((PHI_[oPHI+L+K_[oK]*s1PHI] + TEMP4)*TEMP3)**2
                                    _p9 = 265
                                if _p9 == 265:
                                    ERK = ERK + (TEMP4*TEMP3)**2
                                break
                        _t11 = KM2
                        if _t11 < 0:
                            _p2 = 280
                            continue
                        if _t11 == 0:
                            _p2 = 275
                            continue
                        _p2 = 270
                        continue
                    if _p2 == 270:
                        ERKM2 = ABSH*SIG_[oSIG+KM1]*GSTR[KM2-1]*sqrt(ERKM2)
                        _p2 = 275
                    if _p2 == 275:
                        ERKM1 = ABSH*SIG_[oSIG+K_[oK]]*GSTR[KM1-1]*sqrt(ERKM1)
                        _p2 = 280
                    if _p2 == 280:
                        TEMP5 = ABSH*sqrt(ERK)
                        ERR = TEMP5*(G_[oG+K_[oK]] - G_[oG+KP1])
                        ERK = TEMP5*SIG_[oSIG+KP1]*GSTR[K_[oK]-1]
                        KNEW = K_[oK]
                        _t12 = KM2
                        if _t12 < 0:
                            _p2 = 299
                            continue
                        if _t12 == 0:
                            _p2 = 290
                            continue
                        _p2 = 285
                        continue
                    if _p2 == 285:
                        if max(ERKM1, ERKM2) <= ERK:
                            KNEW = KM1
                        _p2 = 299
                        continue
                    if _p2 == 290:
                        if ERKM1 <= 0.5*ERK:
                            KNEW = KM1
                        _p2 = 299
                    if _p2 == 299:
                        if not ERR <= EPS_[oEPS]:
                            _p13 = 0
                            while True:
                                if _p13 == 0:
                                    PHASE1_[oPHASE1] = False
                                    X_[oX] = XOLD_[oXOLD]
                                    _r14 = range(1, K_[oK] + 1)
                                    for I in _r14:
                                        TEMP1 = 1.0/BETA_[oBETA+I]
                                        IP1 = I + 1
                                        for L in range(1, NEQN + 1):
                                            PHI_[oPHI+L+I*s1PHI] = TEMP1*(PHI_[oPHI+L+I*s1PHI] - PHI_[oPHI+L+IP1*s1PHI])
                                    else: I = _r14.start + len(_r14)*_r14.step
                                    if not K_[oK] < 2:
                                        _r15 = range(2, K_[oK] + 1)
                                        for I in _r15:
                                            PSI_[oPSI+I-1] = PSI_[oPSI+I] - H_[oH]
                                        else: I = _r15.start + len(_r15)*_r15.step
                                    IFAIL = IFAIL + 1
                                    TEMP2 = 0.5
                                    _t16 = IFAIL - 3
                                    if _t16 < 0:
                                        _p13 = 335
                                        continue
                                    if _t16 == 0:
                                        _p13 = 330
                                        continue
                                    _p13 = 325
                                    continue
                                if _p13 == 325:
                                    if P5EPS < 0.25*ERK:
                                        TEMP2 = sqrt(P5EPS/ERK)
                                    _p13 = 330
                                if _p13 == 330:
                                    KNEW = 1
                                    _p13 = 335
                                if _p13 == 335:
                                    H_[oH] = TEMP2*H_[oH]
                                    K_[oK] = KNEW
                                    NS_[oNS] = 0
                                    if not abs(H_[oH]) >= FOURU*abs(X_[oX]):
                                        CRASH_[oCRASH] = True
                                        H_[oH] = _sign(FOURU*abs(X_[oX]), H_[oH])
                                        EPS_[oEPS] = EPS_[oEPS] + EPS_[oEPS]
                                        return
                                    _j = 100
                                    break
                                break
                            if _j: break
                    break
                if _j:
                    _j = 0; continue
                break
            KOLD_[oKOLD] = K_[oK]
            HOLD_[oHOLD] = H_[oH]
            TEMP1 = H_[oH]*G_[oG+KP1]
            if not NORND_[oNORND]:
                for L in range(1, NEQN + 1):
                    TEMP3 = Y_[oY+L]
                    RHO = TEMP1*(YP_[oYP+L] - PHI_[oPHI+L+s1PHI]) - PHI_[oPHI+L+16*s1PHI]
                    Y_[oY+L] = P_[oP+L] + RHO
                    PHI_[oPHI+L+15*s1PHI] = Y_[oY+L] - P_[oP+L] - RHO
                    P_[oP+L] = TEMP3
            else:
                for L in range(1, NEQN + 1):
                    TEMP3 = Y_[oY+L]
                    Y_[oY+L] = P_[oP+L] + TEMP1*(YP_[oYP+L] - PHI_[oPHI+L+s1PHI])
                    P_[oP+L] = TEMP3
            _DF(_X, _Y, _YP, _RPAR, _IPAR)
            for L in range(1, NEQN + 1):
                PHI_[oPHI+L+KP1*s1PHI] = YP_[oYP+L] - PHI_[oPHI+L+s1PHI]
                PHI_[oPHI+L+KP2*s1PHI] = PHI_[oPHI+L+KP1*s1PHI] - PHI_[oPHI+L+KP2*s1PHI]
            _r17 = range(1, K_[oK] + 1)
            for I in _r17:
                for L in range(1, NEQN + 1):
                    PHI_[oPHI+L+I*s1PHI] = PHI_[oPHI+L+I*s1PHI] + PHI_[oPHI+L+KP1*s1PHI]
            else: I = _r17.start + len(_r17)*_r17.step
            ERKP1 = 0.0
            if KNEW == KM1 or K_[oK] == 12:
                PHASE1_[oPHASE1] = False
            if not PHASE1_[oPHASE1]:
                if KNEW == KM1:
                    _p1 = 455
                    continue
                if KP1 > NS_[oNS]:
                    _p1 = 460
                    continue
                for L in range(1, NEQN + 1):
                    ERKP1 = ERKP1 + (PHI_[oPHI+L+KP2*s1PHI]/WT_[oWT+L])**2
                ERKP1 = ABSH*GSTR[KP1-1]*sqrt(ERKP1)
                if not K_[oK] > 1:
                    if ERKP1 >= 0.5*ERK:
                        _p1 = 460
                        continue
                    _p1 = 450
                    continue
                if ERKM1 <= min(ERK, ERKP1):
                    _p1 = 455
                    continue
                if ERKP1 >= ERK or K_[oK] == 12:
                    _p1 = 460
                    continue
            _p1 = 450
        if _p1 == 450:
            K_[oK] = KP1
            ERK = ERKP1
            _p1 = 460
            continue
        if _p1 == 455:
            K_[oK] = KM1
            ERK = ERKM1
            _p1 = 460
        if _p1 == 460:
            HNEW = H_[oH] + H_[oH]
            if PHASE1_[oPHASE1]:
                H_[oH] = HNEW
                return
            if P5EPS >= ERK*TWO[K_[oK]]:
                H_[oH] = HNEW
                return
            HNEW = H_[oH]
            if P5EPS >= ERK:
                H_[oH] = HNEW
                return
            TEMP2 = float(K_[oK] + 1)
            R = _pow(P5EPS/ERK, 1.0/TEMP2)
            HNEW = ABSH*max(0.5, min(0.9, R))
            HNEW = _sign(max(HNEW, FOURU*abs(X_[oX])), H_[oH])
            H_[oH] = HNEW
            return
        break
