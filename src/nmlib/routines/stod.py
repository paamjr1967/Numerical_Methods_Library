from .._rt import _common, _pow
from .cfod import cfod
from .pjac import pjac
from .slvs import slvs
from .vnwrms import vnwrms

C_DEBDF1 = _common('DEBDF1', 251)

def stod(_NEQ, _Y, _YH, _NYH, _YH1, _EWT, _SAVF, _ACOR, _WM, _IWM, _F, _JAC, _RPAR, _IPAR):
    """Subsidiary to DEBDF"""
    NEQ = _NEQ[0][_NEQ[1]]
    NYH = _NYH[0][_NYH[1]]
    I = I1 = IREDO = IRET = J = M = NCF = NEWQ = 0
    DCON = DDN = DEL = DELP = DSM = DUP = EXDN = EXSM = EXUP = R = RH = RHDN = 0.0
    RHSM = RHUP = TOLD = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YH_, oYH_ = _YH
    s1YH = NYH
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
            C_DEBDF1[240] = 0
            TOLD = C_DEBDF1[216]
            NCF = 0
            if C_DEBDF1[239] > 0:
                _p1 = 200
                continue
            if C_DEBDF1[239] != -1:
                if C_DEBDF1[239] == -2:
                    _p1 = 160
                    continue
                C_DEBDF1[234] = C_DEBDF1[244] + 1
                C_DEBDF1[246] = 1
                C_DEBDF1[241] = 2
                C_DEBDF1[232] = 2
                C_DEBDF1[174] = 10000.0
                C_DEBDF1[173] = 0.0
                C_DEBDF1[211] = 1.0
                C_DEBDF1[2] = 0.7
                DELP = 0.0
                C_DEBDF1[172] = C_DEBDF1[212]
                C_DEBDF1[235] = C_DEBDF1[242]
                C_DEBDF1[237] = 0
                IRET = 3
            else:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        C_DEBDF1[233] = C_DEBDF1[243]
                        C_DEBDF1[234] = C_DEBDF1[244] + 1
                        if C_DEBDF1[232] == 1:
                            C_DEBDF1[232] = 2
                        if C_DEBDF1[242] != C_DEBDF1[235]:
                            cfod((C_DEBDF1, 242), (C_DEBDF1, 16), (C_DEBDF1, 175))
                            C_DEBDF1[235] = C_DEBDF1[242]
                            if C_DEBDF1[246] > C_DEBDF1[244]:
                                _p2 = 120
                                continue
                            C_DEBDF1[232] = C_DEBDF1[241]
                            IRET = 1
                            _p1 = 150
                            _j = 150
                            break
                        if C_DEBDF1[246] <= C_DEBDF1[244]:
                            _p1 = 160
                            _j = 160
                            break
                        _p2 = 120
                    if _p2 == 120:
                        C_DEBDF1[246] = C_DEBDF1[244]
                        C_DEBDF1[241] = C_DEBDF1[234]
                        for I in range(1, C_DEBDF1[241] + 1):
                            C_DEBDF1[I+2] = C_DEBDF1[I+C_DEBDF1[246]*13+2]
                        C_DEBDF1[236] = C_DEBDF1[246]*NYH
                        C_DEBDF1[173] = C_DEBDF1[173]*C_DEBDF1[3]/C_DEBDF1[211]
                        C_DEBDF1[211] = C_DEBDF1[3]
                        C_DEBDF1[1] = 0.5/(C_DEBDF1[246] + 2)
                        DDN = vnwrms((C_DEBDF1, 245), _SAVF, _EWT)/C_DEBDF1[C_DEBDF1[241]*3+172]
                        EXDN = 1.0/C_DEBDF1[241]
                        RHDN = 1.0/(1.3*_pow(DDN, EXDN) + 1.3e-06)
                        RH = min(RHDN, 1.0)
                        IREDO = 3
                        if C_DEBDF1[212] == C_DEBDF1[172]:
                            _p1 = 170
                            _j = 170
                            break
                        RH = min(RH, abs(C_DEBDF1[212]/C_DEBDF1[172]))
                        C_DEBDF1[212] = C_DEBDF1[172]
                        _p1 = 175
                        _j = 175
                        break
                    break
                if _j:
                    _j = 0; continue
            cfod((C_DEBDF1, 242), (C_DEBDF1, 16), (C_DEBDF1, 175))
            _p1 = 150
        if _p1 == 150:
            for I in range(1, C_DEBDF1[241] + 1):
                C_DEBDF1[I+2] = C_DEBDF1[I+C_DEBDF1[246]*13+2]
            C_DEBDF1[236] = C_DEBDF1[246]*NYH
            C_DEBDF1[173] = C_DEBDF1[173]*C_DEBDF1[3]/C_DEBDF1[211]
            C_DEBDF1[211] = C_DEBDF1[3]
            C_DEBDF1[1] = 0.5/(C_DEBDF1[246] + 2)
            _t3 = IRET
            if _t3 == 1:
                _p1 = 160
                continue
            if _t3 == 2:
                _p1 = 170
                continue
            if _t3 == 3:
                _p1 = 200
                continue
            _p1 = 160
        if _p1 == 160:
            if C_DEBDF1[212] == C_DEBDF1[172]:
                _p1 = 200
                continue
            RH = C_DEBDF1[212]/C_DEBDF1[172]
            C_DEBDF1[212] = C_DEBDF1[172]
            IREDO = 3
            _p1 = 175
            continue
        if _p1 == 170:
            RH = max(RH, C_DEBDF1[213]/abs(C_DEBDF1[212]))
            _p1 = 175
        if _p1 == 175:
            RH = min(RH, C_DEBDF1[174])
            RH = RH/max(1.0, abs(C_DEBDF1[212])*C_DEBDF1[214]*RH)
            R = 1.0
            for J in range(2, C_DEBDF1[241] + 1):
                R = R*RH
                for I in range(1, C_DEBDF1[245] + 1):
                    YH_[oYH+I+J*s1YH] = YH_[oYH+I+J*s1YH]*R
            C_DEBDF1[212] = C_DEBDF1[212]*RH
            C_DEBDF1[173] = C_DEBDF1[173]*RH
            C_DEBDF1[232] = C_DEBDF1[241]
            if IREDO == 0:
                _p1 = 680
                continue
            _p1 = 200
        if _p1 == 200:
            if abs(C_DEBDF1[173] - 1.0) > 0.3:
                C_DEBDF1[233] = C_DEBDF1[243]
            if C_DEBDF1[247] >= C_DEBDF1[237] + 20:
                C_DEBDF1[233] = C_DEBDF1[243]
            C_DEBDF1[216] = C_DEBDF1[216] + C_DEBDF1[212]
            I1 = C_DEBDF1[236] + 1
            for JB in range(1, C_DEBDF1[246] + 1):
                I1 = I1 - NYH
                for I in range(I1, C_DEBDF1[236] + 1):
                    YH1_[oYH1+I] = YH1_[oYH1+I] + YH1_[oYH1+I + NYH]
            C_DEBDF1[225] = C_DEBDF1[225] + 1
            while True:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        M = 0
                        for I in range(1, C_DEBDF1[245] + 1):
                            Y_[oY+I] = YH_[oYH+I+s1YH]
                        _F((C_DEBDF1, 216), _Y, _SAVF, _RPAR, _IPAR)
                        C_DEBDF1[248] = C_DEBDF1[248] + 1
                        if not C_DEBDF1[233] <= 0:
                            C_DEBDF1[233] = 0
                            C_DEBDF1[173] = 1.0
                            C_DEBDF1[237] = C_DEBDF1[247]
                            C_DEBDF1[2] = 0.7
                            pjac(_NEQ, _Y, _YH, _NYH, _EWT, _ACOR, _SAVF, _WM, _IWM, _F, _JAC, _RPAR, _IPAR)
                            if C_DEBDF1[238] != 0:
                                _p1 = 430
                                _j = 430
                                break
                        for I in range(1, C_DEBDF1[245] + 1):
                            ACOR_[oACOR+I] = 0.0
                        while True:
                            if C_DEBDF1[243] == 0:
                                for I in range(1, C_DEBDF1[245] + 1):
                                    SAVF_[oSAVF+I] = C_DEBDF1[212]*SAVF_[oSAVF+I] - YH_[oYH+I+2*s1YH]
                                    Y_[oY+I] = SAVF_[oSAVF+I] - ACOR_[oACOR+I]
                                DEL = vnwrms((C_DEBDF1, 245), _Y, _EWT)
                                for I in range(1, C_DEBDF1[245] + 1):
                                    Y_[oY+I] = YH_[oYH+I+s1YH] + C_DEBDF1[3]*SAVF_[oSAVF+I]
                                    ACOR_[oACOR+I] = SAVF_[oSAVF+I]
                            else:
                                for I in range(1, C_DEBDF1[245] + 1):
                                    Y_[oY+I] = C_DEBDF1[212]*SAVF_[oSAVF+I] - (YH_[oYH+I+2*s1YH] + ACOR_[oACOR+I])
                                slvs(_WM, _IWM, _Y, _SAVF)
                                if C_DEBDF1[238] != 0:
                                    _p4 = 410
                                    _j = 410
                                    break
                                DEL = vnwrms((C_DEBDF1, 245), _Y, _EWT)
                                for I in range(1, C_DEBDF1[245] + 1):
                                    ACOR_[oACOR+I] = ACOR_[oACOR+I] + Y_[oY+I]
                                    Y_[oY+I] = YH_[oYH+I+s1YH] + C_DEBDF1[3]*ACOR_[oACOR+I]
                            if M != 0:
                                C_DEBDF1[2] = max(0.2*C_DEBDF1[2], DEL/DELP)
                            DCON = DEL*min(1.0, 1.5*C_DEBDF1[2])/(C_DEBDF1[C_DEBDF1[246]*3+173]*C_DEBDF1[1])
                            if DCON <= 1.0:
                                _p1 = 450
                                _j = 450
                                break
                            M = M + 1
                            if M != 3:
                                if M >= 2 and DEL > 2.0*DELP:
                                    _p4 = 410
                                    _j = 410
                                    break
                                DELP = DEL
                                _F((C_DEBDF1, 216), _Y, _SAVF, _RPAR, _IPAR)
                                C_DEBDF1[248] = C_DEBDF1[248] + 1
                                continue
                            break
                        if _j in (410,):
                            _j = 0; continue
                        if _j: break
                        _p4 = 410
                    if _p4 == 410:
                        if C_DEBDF1[233] != 0:
                            C_DEBDF1[233] = C_DEBDF1[243]
                            _j = 220
                            break
                    break
                if _j in (220,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 430
        if _p1 == 430:
            C_DEBDF1[216] = TOLD
            NCF = NCF + 1
            C_DEBDF1[174] = 2.0
            I1 = C_DEBDF1[236] + 1
            for JB in range(1, C_DEBDF1[246] + 1):
                I1 = I1 - NYH
                for I in range(I1, C_DEBDF1[236] + 1):
                    YH1_[oYH1+I] = YH1_[oYH1+I] - YH1_[oYH1+I + NYH]
            if abs(C_DEBDF1[212]) <= C_DEBDF1[213]*1.00001:
                _p1 = 670
                continue
            if NCF == 10:
                _p1 = 670
                continue
            RH = 0.25
            C_DEBDF1[233] = C_DEBDF1[243]
            IREDO = 1
            _p1 = 170
            continue
        if _p1 == 450:
            if C_DEBDF1[243] != 0:
                C_DEBDF1[233] = -1
            if M == 0:
                DSM = DEL/C_DEBDF1[C_DEBDF1[246]*3+173]
            if M > 0:
                DSM = vnwrms((C_DEBDF1, 245), _ACOR, _EWT)/C_DEBDF1[C_DEBDF1[246]*3+173]
            if not DSM > 1.0:
                C_DEBDF1[240] = 0
                IREDO = 0
                C_DEBDF1[247] = C_DEBDF1[247] + 1
                C_DEBDF1[215] = C_DEBDF1[212]
                C_DEBDF1[250] = C_DEBDF1[246]
                for J in range(1, C_DEBDF1[241] + 1):
                    for I in range(1, C_DEBDF1[245] + 1):
                        YH_[oYH+I+J*s1YH] = YH_[oYH+I+J*s1YH] + C_DEBDF1[J+2]*ACOR_[oACOR+I]
                C_DEBDF1[232] = C_DEBDF1[232] - 1
                if C_DEBDF1[232] == 0:
                    _p1 = 520
                    continue
                if C_DEBDF1[232] > 1:
                    _p1 = 690
                    continue
                if C_DEBDF1[241] == C_DEBDF1[234]:
                    _p1 = 690
                    continue
                for I in range(1, C_DEBDF1[245] + 1):
                    YH_[oYH+I+C_DEBDF1[234]*s1YH] = ACOR_[oACOR+I]
                _p1 = 690
                continue
            C_DEBDF1[240] = C_DEBDF1[240] - 1
            C_DEBDF1[216] = TOLD
            I1 = C_DEBDF1[236] + 1
            for JB in range(1, C_DEBDF1[246] + 1):
                I1 = I1 - NYH
                for I in range(I1, C_DEBDF1[236] + 1):
                    YH1_[oYH1+I] = YH1_[oYH1+I] - YH1_[oYH1+I + NYH]
            C_DEBDF1[174] = 2.0
            if abs(C_DEBDF1[212]) <= C_DEBDF1[213]*1.00001:
                _p1 = 660
                continue
            if C_DEBDF1[240] <= -3:
                _p1 = 640
                continue
            IREDO = 2
            RHUP = 0.0
            _p1 = 540
            continue
        if _p1 == 520:
            RHUP = 0.0
            if C_DEBDF1[241] != C_DEBDF1[234]:
                for I in range(1, C_DEBDF1[245] + 1):
                    SAVF_[oSAVF+I] = ACOR_[oACOR+I] - YH_[oYH+I+C_DEBDF1[234]*s1YH]
                DUP = vnwrms((C_DEBDF1, 245), _SAVF, _EWT)/C_DEBDF1[C_DEBDF1[246]*3+174]
                EXUP = 1.0/(C_DEBDF1[241] + 1)
                RHUP = 1.0/(1.4*_pow(DUP, EXUP) + 1.4e-06)
            _p1 = 540
        if _p1 == 540:
            EXSM = 1.0/C_DEBDF1[241]
            RHSM = 1.0/(1.2*_pow(DSM, EXSM) + 1.2e-06)
            RHDN = 0.0
            if C_DEBDF1[246] != 1:
                DDN = vnwrms((C_DEBDF1, 245), (YH_, oYH+C_DEBDF1[241]*s1YH+1), _EWT)/C_DEBDF1[C_DEBDF1[246]*3+172]
                EXDN = 1.0/C_DEBDF1[246]
                RHDN = 1.0/(1.3*_pow(DDN, EXDN) + 1.3e-06)
            if not RHSM >= RHUP:
                if RHUP > RHDN:
                    _p1 = 590
                    continue
            else:
                if RHSM < RHDN:
                    _p1 = 580
                    continue
                NEWQ = C_DEBDF1[246]
                RH = RHSM
                _p1 = 620
                continue
            _p1 = 580
        if _p1 == 580:
            NEWQ = C_DEBDF1[246] - 1
            RH = RHDN
            if C_DEBDF1[240] < 0 and RH > 1.0:
                RH = 1.0
            _p1 = 620
            continue
        if _p1 == 590:
            NEWQ = C_DEBDF1[241]
            RH = RHUP
            if not RH < 1.1:
                R = C_DEBDF1[C_DEBDF1[241]+2]/C_DEBDF1[241]
                for I in range(1, C_DEBDF1[245] + 1):
                    YH_[oYH+I+(NEWQ + 1)*s1YH] = ACOR_[oACOR+I]*R
                _p1 = 630
                continue
            _p1 = 610
        if _p1 == 610:
            C_DEBDF1[232] = 3
            _p1 = 690
            continue
        if _p1 == 620:
            if C_DEBDF1[240] == 0 and RH < 1.1:
                _p1 = 610
                continue
            if C_DEBDF1[240] <= -2:
                RH = min(RH, 0.2)
            if NEWQ == C_DEBDF1[246]:
                _p1 = 170
                continue
            _p1 = 630
        if _p1 == 630:
            C_DEBDF1[246] = NEWQ
            C_DEBDF1[241] = C_DEBDF1[246] + 1
            IRET = 2
            _p1 = 150
            continue
        if _p1 == 640:
            if C_DEBDF1[240] != -10:
                RH = 0.1
                RH = max(C_DEBDF1[213]/abs(C_DEBDF1[212]), RH)
                C_DEBDF1[212] = C_DEBDF1[212]*RH
                for I in range(1, C_DEBDF1[245] + 1):
                    Y_[oY+I] = YH_[oYH+I+s1YH]
                _F((C_DEBDF1, 216), _Y, _SAVF, _RPAR, _IPAR)
                C_DEBDF1[248] = C_DEBDF1[248] + 1
                for I in range(1, C_DEBDF1[245] + 1):
                    YH_[oYH+I+2*s1YH] = C_DEBDF1[212]*SAVF_[oSAVF+I]
                C_DEBDF1[233] = C_DEBDF1[243]
                C_DEBDF1[232] = 5
                if C_DEBDF1[246] == 1:
                    _p1 = 200
                    continue
                C_DEBDF1[246] = 1
                C_DEBDF1[241] = 2
                IRET = 3
                _p1 = 150
                continue
            _p1 = 660
        if _p1 == 660:
            C_DEBDF1[240] = -1
            C_DEBDF1[172] = C_DEBDF1[212]
            C_DEBDF1[239] = 1
            return
        if _p1 == 670:
            C_DEBDF1[240] = -2
            C_DEBDF1[172] = C_DEBDF1[212]
            C_DEBDF1[239] = 1
            return
        if _p1 == 680:
            C_DEBDF1[174] = 10.0
            _p1 = 690
        if _p1 == 690:
            R = 1.0/C_DEBDF1[C_DEBDF1[250]*3+173]
            for I in range(1, C_DEBDF1[245] + 1):
                ACOR_[oACOR+I] = ACOR_[oACOR+I]*R
            C_DEBDF1[172] = C_DEBDF1[212]
            C_DEBDF1[239] = 1
            return
        break
