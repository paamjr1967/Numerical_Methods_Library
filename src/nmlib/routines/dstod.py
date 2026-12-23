from .._rt import _common, _pow
from .dcfod import dcfod
from .dpjac import dpjac
from .dslvs import dslvs
from .dvnrms import dvnrms

C_DDEBD1 = _common('DDEBD1', 251)

def dstod(_NEQ, _Y, _YH, _NYH, _YH1, _EWT, _SAVF, _ACOR, _WM, _IWM, _DF, _DJAC, _RPAR, _IPAR):
    """Subsidiary to DDEBDF"""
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
            C_DDEBD1[240] = 0
            TOLD = C_DDEBD1[216]
            NCF = 0
            if C_DDEBD1[239] > 0:
                _p1 = 160
                continue
            if C_DDEBD1[239] != -1:
                if C_DDEBD1[239] == -2:
                    _p1 = 90
                    continue
                C_DDEBD1[234] = C_DDEBD1[244] + 1
                C_DDEBD1[246] = 1
                C_DDEBD1[241] = 2
                C_DDEBD1[232] = 2
                C_DDEBD1[174] = 10000.0
                C_DDEBD1[173] = 0.0
                C_DDEBD1[211] = 1.0
                C_DDEBD1[2] = 0.7
                DELP = 0.0
                C_DDEBD1[172] = C_DDEBD1[212]
                C_DDEBD1[235] = C_DDEBD1[242]
                C_DDEBD1[237] = 0
                IRET = 3
            else:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        C_DDEBD1[233] = C_DDEBD1[243]
                        C_DDEBD1[234] = C_DDEBD1[244] + 1
                        if C_DDEBD1[232] == 1:
                            C_DDEBD1[232] = 2
                        if C_DDEBD1[242] != C_DDEBD1[235]:
                            dcfod((C_DDEBD1, 242), (C_DDEBD1, 16), (C_DDEBD1, 175))
                            C_DDEBD1[235] = C_DDEBD1[242]
                            if C_DDEBD1[246] > C_DDEBD1[244]:
                                _p2 = 30
                                continue
                            C_DDEBD1[232] = C_DDEBD1[241]
                            IRET = 1
                            _p1 = 60
                            _j = 60
                            break
                        if C_DDEBD1[246] <= C_DDEBD1[244]:
                            _p1 = 90
                            _j = 90
                            break
                        _p2 = 30
                    if _p2 == 30:
                        C_DDEBD1[246] = C_DDEBD1[244]
                        C_DDEBD1[241] = C_DDEBD1[234]
                        for I in range(1, C_DDEBD1[241] + 1):
                            C_DDEBD1[I+2] = C_DDEBD1[I+C_DDEBD1[246]*13+2]
                        C_DDEBD1[236] = C_DDEBD1[246]*NYH
                        C_DDEBD1[173] = C_DDEBD1[173]*C_DDEBD1[3]/C_DDEBD1[211]
                        C_DDEBD1[211] = C_DDEBD1[3]
                        C_DDEBD1[1] = 0.5/(C_DDEBD1[246] + 2)
                        DDN = dvnrms((C_DDEBD1, 245), _SAVF, _EWT)/C_DDEBD1[C_DDEBD1[241]*3+172]
                        EXDN = 1.0/C_DDEBD1[241]
                        RHDN = 1.0/(1.3*_pow(DDN, EXDN) + 1.3e-06)
                        RH = min(RHDN, 1.0)
                        IREDO = 3
                        if C_DDEBD1[212] == C_DDEBD1[172]:
                            _p1 = 660
                            _j = 660
                            break
                        RH = min(RH, abs(C_DDEBD1[212]/C_DDEBD1[172]))
                        C_DDEBD1[212] = C_DDEBD1[172]
                        _p1 = 100
                        _j = 100
                        break
                    break
                if _j:
                    _j = 0; continue
            dcfod((C_DDEBD1, 242), (C_DDEBD1, 16), (C_DDEBD1, 175))
            _p1 = 60
        if _p1 == 60:
            _p1 = 70
        if _p1 == 70:
            for I in range(1, C_DDEBD1[241] + 1):
                C_DDEBD1[I+2] = C_DDEBD1[I+C_DDEBD1[246]*13+2]
            C_DDEBD1[236] = C_DDEBD1[246]*NYH
            C_DDEBD1[173] = C_DDEBD1[173]*C_DDEBD1[3]/C_DDEBD1[211]
            C_DDEBD1[211] = C_DDEBD1[3]
            C_DDEBD1[1] = 0.5/(C_DDEBD1[246] + 2)
            _t3 = IRET
            if _t3 == 1:
                _p1 = 90
                continue
            if _t3 == 2:
                _p1 = 660
                continue
            if _t3 == 3:
                _p1 = 160
                continue
            _p1 = 90
        if _p1 == 90:
            if C_DDEBD1[212] == C_DDEBD1[172]:
                _p1 = 160
                continue
            RH = C_DDEBD1[212]/C_DDEBD1[172]
            C_DDEBD1[212] = C_DDEBD1[172]
            IREDO = 3
            _p1 = 100
        if _p1 == 100:
            _p1 = 110
        if _p1 == 110:
            RH = min(RH, C_DDEBD1[174])
            RH = RH/max(1.0, abs(C_DDEBD1[212])*C_DDEBD1[214]*RH)
            R = 1.0
            for J in range(2, C_DDEBD1[241] + 1):
                R = R*RH
                for I in range(1, C_DDEBD1[245] + 1):
                    YH_[oYH+I+J*s1YH] = YH_[oYH+I+J*s1YH]*R
            C_DDEBD1[212] = C_DDEBD1[212]*RH
            C_DDEBD1[173] = C_DDEBD1[173]*RH
            C_DDEBD1[232] = C_DDEBD1[241]
            if IREDO == 0:
                C_DDEBD1[174] = 10.0
                R = 1.0/C_DDEBD1[C_DDEBD1[250]*3+173]
                for I in range(1, C_DDEBD1[245] + 1):
                    ACOR_[oACOR+I] = ACOR_[oACOR+I]*R
                _p1 = 690
                continue
            _p1 = 160
        if _p1 == 160:
            while True:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        if abs(C_DDEBD1[173] - 1.0) > 0.3:
                            C_DDEBD1[233] = C_DDEBD1[243]
                        if C_DDEBD1[247] >= C_DDEBD1[237] + 20:
                            C_DDEBD1[233] = C_DDEBD1[243]
                        C_DDEBD1[216] = C_DDEBD1[216] + C_DDEBD1[212]
                        I1 = C_DDEBD1[236] + 1
                        for JB in range(1, C_DDEBD1[246] + 1):
                            I1 = I1 - NYH
                            for I in range(I1, C_DDEBD1[236] + 1):
                                YH1_[oYH1+I] = YH1_[oYH1+I] + YH1_[oYH1+I + NYH]
                        C_DDEBD1[225] = C_DDEBD1[225] + 1
                        while True:
                            _p5 = 0
                            while True:
                                if _p5 == 0:
                                    M = 0
                                    for I in range(1, C_DDEBD1[245] + 1):
                                        Y_[oY+I] = YH_[oYH+I+s1YH]
                                    _DF((C_DDEBD1, 216), _Y, _SAVF, _RPAR, _IPAR)
                                    C_DDEBD1[248] = C_DDEBD1[248] + 1
                                    if not C_DDEBD1[233] <= 0:
                                        C_DDEBD1[233] = 0
                                        C_DDEBD1[173] = 1.0
                                        C_DDEBD1[237] = C_DDEBD1[247]
                                        C_DDEBD1[2] = 0.7
                                        dpjac(_NEQ, _Y, _YH, _NYH, _EWT, _ACOR, _SAVF, _WM, _IWM, _DF, _DJAC, _RPAR, _IPAR)
                                        if C_DDEBD1[238] != 0:
                                            _p4 = 440
                                            _j = 440
                                            break
                                    for I in range(1, C_DDEBD1[245] + 1):
                                        ACOR_[oACOR+I] = 0.0
                                    while True:
                                        if C_DDEBD1[243] == 0:
                                            for I in range(1, C_DDEBD1[245] + 1):
                                                SAVF_[oSAVF+I] = C_DDEBD1[212]*SAVF_[oSAVF+I] - YH_[oYH+I+2*s1YH]
                                                Y_[oY+I] = SAVF_[oSAVF+I] - ACOR_[oACOR+I]
                                            DEL = dvnrms((C_DDEBD1, 245), _Y, _EWT)
                                            for I in range(1, C_DDEBD1[245] + 1):
                                                Y_[oY+I] = YH_[oYH+I+s1YH] + C_DDEBD1[3]*SAVF_[oSAVF+I]
                                                ACOR_[oACOR+I] = SAVF_[oSAVF+I]
                                        else:
                                            for I in range(1, C_DDEBD1[245] + 1):
                                                Y_[oY+I] = C_DDEBD1[212]*SAVF_[oSAVF+I] - (YH_[oYH+I+2*s1YH] + ACOR_[oACOR+I])
                                            dslvs(_WM, _IWM, _Y, _SAVF)
                                            if C_DDEBD1[238] != 0:
                                                _p5 = 430
                                                _j = 430
                                                break
                                            DEL = dvnrms((C_DDEBD1, 245), _Y, _EWT)
                                            for I in range(1, C_DDEBD1[245] + 1):
                                                ACOR_[oACOR+I] = ACOR_[oACOR+I] + Y_[oY+I]
                                                Y_[oY+I] = YH_[oYH+I+s1YH] + C_DDEBD1[3]*ACOR_[oACOR+I]
                                        if M != 0:
                                            C_DDEBD1[2] = max(0.2*C_DDEBD1[2], DEL/DELP)
                                        DCON = DEL*min(1.0, 1.5*C_DDEBD1[2])/(C_DDEBD1[C_DDEBD1[246]*3+173]*C_DDEBD1[1])
                                        if not DCON > 1.0:
                                            if C_DDEBD1[243] != 0:
                                                C_DDEBD1[233] = -1
                                            if M == 0:
                                                DSM = DEL/C_DDEBD1[C_DDEBD1[246]*3+173]
                                            if M > 0:
                                                DSM = dvnrms((C_DDEBD1, 245), _ACOR, _EWT)/C_DDEBD1[C_DDEBD1[246]*3+173]
                                            if not DSM > 1.0:
                                                _p6 = 0
                                                while True:
                                                    if _p6 == 0:
                                                        C_DDEBD1[240] = 0
                                                        IREDO = 0
                                                        C_DDEBD1[247] = C_DDEBD1[247] + 1
                                                        C_DDEBD1[215] = C_DDEBD1[212]
                                                        C_DDEBD1[250] = C_DDEBD1[246]
                                                        for J in range(1, C_DDEBD1[241] + 1):
                                                            for I in range(1, C_DDEBD1[245] + 1):
                                                                YH_[oYH+I+J*s1YH] = YH_[oYH+I+J*s1YH] + C_DDEBD1[J+2]*ACOR_[oACOR+I]
                                                        C_DDEBD1[232] = C_DDEBD1[232] - 1
                                                        if C_DDEBD1[232] == 0:
                                                            RHUP = 0.0
                                                            if C_DDEBD1[241] == C_DDEBD1[234]:
                                                                _p4 = 490
                                                                _j = 490
                                                                break
                                                            for I in range(1, C_DDEBD1[245] + 1):
                                                                SAVF_[oSAVF+I] = ACOR_[oACOR+I] - YH_[oYH+I+C_DDEBD1[234]*s1YH]
                                                            DUP = dvnrms((C_DDEBD1, 245), _SAVF, _EWT)/C_DDEBD1[C_DDEBD1[246]*3+174]
                                                            EXUP = 1.0/(C_DDEBD1[241] + 1)
                                                            RHUP = 1.0/(1.4*_pow(DUP, EXUP) + 1.4e-06)
                                                            _p4 = 490
                                                            _j = 490
                                                            break
                                                        if not C_DDEBD1[232] > 1:
                                                            if C_DDEBD1[241] == C_DDEBD1[234]:
                                                                _p6 = 360
                                                                continue
                                                            for I in range(1, C_DDEBD1[245] + 1):
                                                                YH_[oYH+I+C_DDEBD1[234]*s1YH] = ACOR_[oACOR+I]
                                                        _p6 = 360
                                                    if _p6 == 360:
                                                        R = 1.0/C_DDEBD1[C_DDEBD1[250]*3+173]
                                                        for I in range(1, C_DDEBD1[245] + 1):
                                                            ACOR_[oACOR+I] = ACOR_[oACOR+I]*R
                                                        _p1 = 690
                                                        _j = 690
                                                        break
                                                    break
                                                if _j: break
                                            C_DDEBD1[240] = C_DDEBD1[240] - 1
                                            C_DDEBD1[216] = TOLD
                                            I1 = C_DDEBD1[236] + 1
                                            for JB in range(1, C_DDEBD1[246] + 1):
                                                I1 = I1 - NYH
                                                for I in range(I1, C_DDEBD1[236] + 1):
                                                    YH1_[oYH1+I] = YH1_[oYH1+I] - YH1_[oYH1+I + NYH]
                                            C_DDEBD1[174] = 2.0
                                            if not abs(C_DDEBD1[212]) > C_DDEBD1[213]*1.00001:
                                                C_DDEBD1[240] = -1
                                                _p1 = 690
                                                _j = 690
                                                break
                                            if C_DDEBD1[240] <= -3:
                                                _p4 = 610
                                                _j = 610
                                                break
                                            IREDO = 2
                                            RHUP = 0.0
                                            _p4 = 490
                                            _j = 490
                                            break
                                        M = M + 1
                                        if M != 3:
                                            if M >= 2 and DEL > 2.0*DELP:
                                                _p5 = 430
                                                _j = 430
                                                break
                                            DELP = DEL
                                            _DF((C_DDEBD1, 216), _Y, _SAVF, _RPAR, _IPAR)
                                            C_DDEBD1[248] = C_DDEBD1[248] + 1
                                            continue
                                        break
                                    if _j in (430,):
                                        _j = 0; continue
                                    if _j: break
                                    _p5 = 430
                                if _p5 == 430:
                                    if C_DDEBD1[233] != 0:
                                        C_DDEBD1[233] = C_DDEBD1[243]
                                        _j = 200
                                        break
                                break
                            if _j in (200,):
                                _j = 0; continue
                            if _j: break
                            break
                        if _j in (440, 490, 610,):
                            _j = 0; continue
                        if _j: break
                        _p4 = 440
                    if _p4 == 440:
                        C_DDEBD1[216] = TOLD
                        NCF = NCF + 1
                        C_DDEBD1[174] = 2.0
                        I1 = C_DDEBD1[236] + 1
                        for JB in range(1, C_DDEBD1[246] + 1):
                            I1 = I1 - NYH
                            for I in range(I1, C_DDEBD1[236] + 1):
                                YH1_[oYH1+I] = YH1_[oYH1+I] - YH1_[oYH1+I + NYH]
                        if not abs(C_DDEBD1[212]) > C_DDEBD1[213]*1.00001:
                            C_DDEBD1[240] = -2
                            _p1 = 690
                            _j = 690
                            break
                        if NCF == 10:
                            C_DDEBD1[240] = -2
                            _p1 = 690
                            _j = 690
                            break
                        RH = 0.25
                        C_DDEBD1[233] = C_DDEBD1[243]
                        IREDO = 1
                        _p1 = 650
                        _j = 650
                        break
                    if _p4 == 490:
                        EXSM = 1.0/C_DDEBD1[241]
                        RHSM = 1.0/(1.2*_pow(DSM, EXSM) + 1.2e-06)
                        RHDN = 0.0
                        if C_DDEBD1[246] != 1:
                            DDN = dvnrms((C_DDEBD1, 245), (YH_, oYH+C_DDEBD1[241]*s1YH+1), _EWT)/C_DDEBD1[C_DDEBD1[246]*3+172]
                            EXDN = 1.0/C_DDEBD1[246]
                            RHDN = 1.0/(1.3*_pow(DDN, EXDN) + 1.3e-06)
                        if not RHSM >= RHUP:
                            if not RHUP <= RHDN:
                                NEWQ = C_DDEBD1[241]
                                RH = RHUP
                                if not RH >= 1.1:
                                    C_DDEBD1[232] = 3
                                    R = 1.0/C_DDEBD1[C_DDEBD1[250]*3+173]
                                    for I in range(1, C_DDEBD1[245] + 1):
                                        ACOR_[oACOR+I] = ACOR_[oACOR+I]*R
                                    _p1 = 690
                                    _j = 690
                                    break
                                R = C_DDEBD1[C_DDEBD1[241]+2]/C_DDEBD1[241]
                                for I in range(1, C_DDEBD1[245] + 1):
                                    YH_[oYH+I+(NEWQ + 1)*s1YH] = ACOR_[oACOR+I]*R
                                C_DDEBD1[246] = NEWQ
                                C_DDEBD1[241] = C_DDEBD1[246] + 1
                                IRET = 2
                                _p1 = 680
                                _j = 680
                                break
                        else:
                            if RHSM < RHDN:
                                _p4 = 580
                                continue
                            NEWQ = C_DDEBD1[246]
                            RH = RHSM
                            if not (C_DDEBD1[240] == 0 and RH < 1.1):
                                if C_DDEBD1[240] <= -2:
                                    RH = min(RH, 0.2)
                                if NEWQ == C_DDEBD1[246]:
                                    _p1 = 650
                                    _j = 650
                                    break
                                C_DDEBD1[246] = NEWQ
                                C_DDEBD1[241] = C_DDEBD1[246] + 1
                                IRET = 2
                                _p1 = 680
                                _j = 680
                                break
                            C_DDEBD1[232] = 3
                            R = 1.0/C_DDEBD1[C_DDEBD1[250]*3+173]
                            for I in range(1, C_DDEBD1[245] + 1):
                                ACOR_[oACOR+I] = ACOR_[oACOR+I]*R
                            _p1 = 690
                            _j = 690
                            break
                        _p4 = 580
                    if _p4 == 580:
                        NEWQ = C_DDEBD1[246] - 1
                        RH = RHDN
                        if C_DDEBD1[240] < 0 and RH > 1.0:
                            RH = 1.0
                        if not (C_DDEBD1[240] == 0 and RH < 1.1):
                            if C_DDEBD1[240] <= -2:
                                RH = min(RH, 0.2)
                            if NEWQ == C_DDEBD1[246]:
                                _p1 = 650
                                _j = 650
                                break
                            C_DDEBD1[246] = NEWQ
                            C_DDEBD1[241] = C_DDEBD1[246] + 1
                            IRET = 2
                            _p1 = 680
                            _j = 680
                            break
                        C_DDEBD1[232] = 3
                        R = 1.0/C_DDEBD1[C_DDEBD1[250]*3+173]
                        for I in range(1, C_DDEBD1[245] + 1):
                            ACOR_[oACOR+I] = ACOR_[oACOR+I]*R
                        _p1 = 690
                        _j = 690
                        break
                    if _p4 == 610:
                        if C_DDEBD1[240] == -10:
                            C_DDEBD1[240] = -1
                            _p1 = 690
                            _j = 690
                            break
                        RH = 0.1
                        RH = max(C_DDEBD1[213]/abs(C_DDEBD1[212]), RH)
                        C_DDEBD1[212] = C_DDEBD1[212]*RH
                        for I in range(1, C_DDEBD1[245] + 1):
                            Y_[oY+I] = YH_[oYH+I+s1YH]
                        _DF((C_DDEBD1, 216), _Y, _SAVF, _RPAR, _IPAR)
                        C_DDEBD1[248] = C_DDEBD1[248] + 1
                        for I in range(1, C_DDEBD1[245] + 1):
                            YH_[oYH+I+2*s1YH] = C_DDEBD1[212]*SAVF_[oSAVF+I]
                        C_DDEBD1[233] = C_DDEBD1[243]
                        C_DDEBD1[232] = 5
                        if C_DDEBD1[246] != 1:
                            _p1 = 670
                            _j = 670
                            break
                        _j = 170
                        break
                    break
                if _j in (170,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 650
        if _p1 == 650:
            _p1 = 660
        if _p1 == 660:
            RH = max(RH, C_DDEBD1[213]/abs(C_DDEBD1[212]))
            _p1 = 110
            continue
        if _p1 == 670:
            C_DDEBD1[246] = 1
            C_DDEBD1[241] = 2
            IRET = 3
            _p1 = 680
        if _p1 == 680:
            _p1 = 70
            continue
        if _p1 == 690:
            C_DDEBD1[172] = C_DDEBD1[212]
            C_DDEBD1[239] = 1
            return
        break
