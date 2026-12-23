from .cdiv import cdiv
from .csroot import csroot

def comlr2(_NM, _N, _LOW, _IGH, _INT, _HR, _HI, _WR, _WI, _ZR, _ZI, _IERR):
    """Compute the eigenvalues and eigenvectors of a complex upper Hessenberg matrix using the modified LR method."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    IERR_, oIERR = _IERR
    XI_ = [0.0]
    XR_ = [0.0]
    ZZI_ = [0.0]
    ZZR_ = [0.0]
    I = J = K = L = M = EN = II = JJ = LL = MM = NN = IM1 = 0
    IP1 = ITN = ITS = MP1 = ENM1 = IEND = 0
    SI = SR = TI = TR = YI = YR = NORM = S1 = S2 = 0.0
    INT_, oINT_ = _INT
    oINT = oINT_ - 1
    HR_, oHR_ = _HR
    s1HR = NM
    oHR = oHR_ - s1HR - 1
    HI_, oHI_ = _HI
    s1HI = NM
    oHI = oHI_ - s1HI - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    WI_, oWI_ = _WI
    oWI = oWI_ - 1
    ZR_, oZR_ = _ZR
    s1ZR = NM
    oZR = oZR_ - s1ZR - 1
    ZI_, oZI_ = _ZI
    s1ZI = NM
    oZI = oZI_ - s1ZI - 1
    _j = 0
    IERR_[oIERR] = 0
    _r1 = range(1, N + 1)
    for I in _r1:
        _r2 = range(1, N + 1)
        for J in _r2:
            ZR_[oZR+I+J*s1ZR] = 0.0
            ZI_[oZI+I+J*s1ZI] = 0.0
            if I == J:
                ZR_[oZR+I+J*s1ZR] = 1.0
        else: J = _r2.start + len(_r2)*_r2.step
    else: I = _r1.start + len(_r1)*_r1.step
    IEND = IGH - LOW - 1
    if not IEND <= 0:
        for II in range(1, IEND + 1):
            I = IGH - II
            IP1 = I + 1
            for K in range(IP1, IGH + 1):
                ZR_[oZR+K+I*s1ZR] = HR_[oHR+K+(I - 1)*s1HR]
                ZI_[oZI+K+I*s1ZI] = HI_[oHI+K+(I - 1)*s1HI]
            J = INT_[oINT+I]
            if I != J:
                for K in range(I, IGH + 1):
                    ZR_[oZR+I+K*s1ZR] = ZR_[oZR+J+K*s1ZR]
                    ZI_[oZI+I+K*s1ZI] = ZI_[oZI+J+K*s1ZI]
                    ZR_[oZR+J+K*s1ZR] = 0.0
                    ZI_[oZI+J+K*s1ZI] = 0.0
                ZR_[oZR+J+I*s1ZR] = 1.0
    _r3 = range(1, N + 1)
    for I in _r3:
        if not (I >= LOW and I <= IGH):
            WR_[oWR+I] = HR_[oHR+I+I*s1HR]
            WI_[oWI+I] = HI_[oHI+I+I*s1HI]
    else: I = _r3.start + len(_r3)*_r3.step
    EN = IGH
    TR = 0.0
    TI = 0.0
    ITN = 30*N
    while True:
        if not EN < LOW:
            ITS = 0
            ENM1 = EN - 1
            while True:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        for LL in range(LOW, EN + 1):
                            L = EN + LOW - LL
                            if L == LOW:
                                _p4 = 300
                                _j = 300
                                break
                            S1 = abs(HR_[oHR+L+(L - 1)*s1HR-1]) + abs(HI_[oHI+L+(L - 1)*s1HI-1]) + abs(HR_[oHR+L+L*s1HR]) + abs(HI_[oHI+L+L*s1HI])
                            S2 = S1 + abs(HR_[oHR+L+(L - 1)*s1HR]) + abs(HI_[oHI+L+(L - 1)*s1HI])
                            if S2 == S1:
                                _p4 = 300
                                _j = 300
                                break
                        if _j:
                            _j = 0; continue
                        _p4 = 300
                    if _p4 == 300:
                        if L != EN:
                            _p5 = 0
                            while True:
                                if _p5 == 0:
                                    if ITN == 0:
                                        IERR_[oIERR] = EN
                                        return
                                    if not (ITS == 10 or ITS == 20):
                                        SR = HR_[oHR+EN+EN*s1HR]
                                        SI = HI_[oHI+EN+EN*s1HI]
                                        XR_[0] = HR_[oHR+ENM1+EN*s1HR]*HR_[oHR+EN+ENM1*s1HR] - HI_[oHI+ENM1+EN*s1HI]*HI_[oHI+EN+ENM1*s1HI]
                                        XI_[0] = HR_[oHR+ENM1+EN*s1HR]*HI_[oHI+EN+ENM1*s1HI] + HI_[oHI+ENM1+EN*s1HI]*HR_[oHR+EN+ENM1*s1HR]
                                        if XR_[0] == 0.0 and XI_[0] == 0.0:
                                            _p5 = 340
                                            continue
                                        YR = (HR_[oHR+ENM1+ENM1*s1HR] - SR)/2.0
                                        YI = (HI_[oHI+ENM1+ENM1*s1HI] - SI)/2.0
                                        csroot(([YR*YR - YI*YI + XR_[0]], 0), ([2.0*YR*YI + XI_[0]], 0), (ZZR_, 0), (ZZI_, 0))
                                        if not YR*ZZR_[0] + YI*ZZI_[0] >= 0.0:
                                            ZZR_[0] = -ZZR_[0]
                                            ZZI_[0] = -ZZI_[0]
                                        cdiv((XR_, 0), (XI_, 0), ([YR + ZZR_[0]], 0), ([YI + ZZI_[0]], 0), (XR_, 0), (XI_, 0))
                                        SR = SR - XR_[0]
                                        SI = SI - XI_[0]
                                    else:
                                        SR = abs(HR_[oHR+EN+ENM1*s1HR]) + abs(HR_[oHR+ENM1+(EN - 2)*s1HR])
                                        SI = abs(HI_[oHI+EN+ENM1*s1HI]) + abs(HI_[oHI+ENM1+(EN - 2)*s1HI])
                                    _p5 = 340
                                if _p5 == 340:
                                    _r6 = range(LOW, EN + 1)
                                    for I in _r6:
                                        HR_[oHR+I+I*s1HR] = HR_[oHR+I+I*s1HR] - SR
                                        HI_[oHI+I+I*s1HI] = HI_[oHI+I+I*s1HI] - SI
                                    else: I = _r6.start + len(_r6)*_r6.step
                                    TR = TR + SR
                                    TI = TI + SI
                                    ITS = ITS + 1
                                    ITN = ITN - 1
                                    XR_[0] = abs(HR_[oHR+ENM1+ENM1*s1HR]) + abs(HI_[oHI+ENM1+ENM1*s1HI])
                                    YR = abs(HR_[oHR+EN+ENM1*s1HR]) + abs(HI_[oHI+EN+ENM1*s1HI])
                                    ZZR_[0] = abs(HR_[oHR+EN+EN*s1HR]) + abs(HI_[oHI+EN+EN*s1HI])
                                    for MM in range(L, ENM1 + 1):
                                        M = ENM1 + L - MM
                                        if M == L:
                                            _p5 = 420
                                            _j = 420
                                            break
                                        YI = YR
                                        YR = abs(HR_[oHR+M+(M - 1)*s1HR]) + abs(HI_[oHI+M+(M - 1)*s1HI])
                                        XI_[0] = ZZR_[0]
                                        ZZR_[0] = XR_[0]
                                        XR_[0] = abs(HR_[oHR+M+(M - 1)*s1HR-1]) + abs(HI_[oHI+M+(M - 1)*s1HI-1])
                                        S1 = ZZR_[0]/YI*(ZZR_[0] + XR_[0] + XI_[0])
                                        S2 = S1 + YR
                                        if S2 == S1:
                                            _p5 = 420
                                            _j = 420
                                            break
                                    if _j:
                                        _j = 0; continue
                                    _p5 = 420
                                if _p5 == 420:
                                    MP1 = M + 1
                                    _r7 = range(MP1, EN + 1)
                                    for I in _r7:
                                        IM1 = I - 1
                                        XR_[0] = HR_[oHR+IM1+IM1*s1HR]
                                        XI_[0] = HI_[oHI+IM1+IM1*s1HI]
                                        YR = HR_[oHR+I+IM1*s1HR]
                                        YI = HI_[oHI+I+IM1*s1HI]
                                        if not abs(XR_[0]) + abs(XI_[0]) >= abs(YR) + abs(YI):
                                            _r8 = range(IM1, N + 1)
                                            for J in _r8:
                                                ZZR_[0] = HR_[oHR+IM1+J*s1HR]
                                                HR_[oHR+IM1+J*s1HR] = HR_[oHR+I+J*s1HR]
                                                HR_[oHR+I+J*s1HR] = ZZR_[0]
                                                ZZI_[0] = HI_[oHI+IM1+J*s1HI]
                                                HI_[oHI+IM1+J*s1HI] = HI_[oHI+I+J*s1HI]
                                                HI_[oHI+I+J*s1HI] = ZZI_[0]
                                            else: J = _r8.start + len(_r8)*_r8.step
                                            cdiv((XR_, 0), (XI_, 0), ([YR], 0), ([YI], 0), (ZZR_, 0), (ZZI_, 0))
                                            WR_[oWR+I] = 1.0
                                        else:
                                            cdiv(([YR], 0), ([YI], 0), (XR_, 0), (XI_, 0), (ZZR_, 0), (ZZI_, 0))
                                            WR_[oWR+I] = -1.0
                                        HR_[oHR+I+IM1*s1HR] = ZZR_[0]
                                        HI_[oHI+I+IM1*s1HI] = ZZI_[0]
                                        _r9 = range(I, N + 1)
                                        for J in _r9:
                                            HR_[oHR+I+J*s1HR] = HR_[oHR+I+J*s1HR] - ZZR_[0]*HR_[oHR+IM1+J*s1HR] + ZZI_[0]*HI_[oHI+IM1+J*s1HI]
                                            HI_[oHI+I+J*s1HI] = HI_[oHI+I+J*s1HI] - ZZR_[0]*HI_[oHI+IM1+J*s1HI] - ZZI_[0]*HR_[oHR+IM1+J*s1HR]
                                        else: J = _r9.start + len(_r9)*_r9.step
                                    else: I = _r7.start + len(_r7)*_r7.step
                                    _r10 = range(MP1, EN + 1)
                                    for J in _r10:
                                        XR_[0] = HR_[oHR+J+(J - 1)*s1HR]
                                        XI_[0] = HI_[oHI+J+(J - 1)*s1HI]
                                        HR_[oHR+J+(J - 1)*s1HR] = 0.0
                                        HI_[oHI+J+(J - 1)*s1HI] = 0.0
                                        if not WR_[oWR+J] <= 0.0:
                                            _r11 = range(1, J + 1)
                                            for I in _r11:
                                                ZZR_[0] = HR_[oHR+I+(J - 1)*s1HR]
                                                HR_[oHR+I+(J - 1)*s1HR] = HR_[oHR+I+J*s1HR]
                                                HR_[oHR+I+J*s1HR] = ZZR_[0]
                                                ZZI_[0] = HI_[oHI+I+(J - 1)*s1HI]
                                                HI_[oHI+I+(J - 1)*s1HI] = HI_[oHI+I+J*s1HI]
                                                HI_[oHI+I+J*s1HI] = ZZI_[0]
                                            else: I = _r11.start + len(_r11)*_r11.step
                                            _r12 = range(LOW, IGH + 1)
                                            for I in _r12:
                                                ZZR_[0] = ZR_[oZR+I+(J - 1)*s1ZR]
                                                ZR_[oZR+I+(J - 1)*s1ZR] = ZR_[oZR+I+J*s1ZR]
                                                ZR_[oZR+I+J*s1ZR] = ZZR_[0]
                                                ZZI_[0] = ZI_[oZI+I+(J - 1)*s1ZI]
                                                ZI_[oZI+I+(J - 1)*s1ZI] = ZI_[oZI+I+J*s1ZI]
                                                ZI_[oZI+I+J*s1ZI] = ZZI_[0]
                                            else: I = _r12.start + len(_r12)*_r12.step
                                        _r13 = range(1, J + 1)
                                        for I in _r13:
                                            HR_[oHR+I+(J - 1)*s1HR] = HR_[oHR+I+(J - 1)*s1HR] + XR_[0]*HR_[oHR+I+J*s1HR] - XI_[0]*HI_[oHI+I+J*s1HI]
                                            HI_[oHI+I+(J - 1)*s1HI] = HI_[oHI+I+(J - 1)*s1HI] + XR_[0]*HI_[oHI+I+J*s1HI] + XI_[0]*HR_[oHR+I+J*s1HR]
                                        else: I = _r13.start + len(_r13)*_r13.step
                                        _r14 = range(LOW, IGH + 1)
                                        for I in _r14:
                                            ZR_[oZR+I+(J - 1)*s1ZR] = ZR_[oZR+I+(J - 1)*s1ZR] + XR_[0]*ZR_[oZR+I+J*s1ZR] - XI_[0]*ZI_[oZI+I+J*s1ZI]
                                            ZI_[oZI+I+(J - 1)*s1ZI] = ZI_[oZI+I+(J - 1)*s1ZI] + XR_[0]*ZI_[oZI+I+J*s1ZI] + XI_[0]*ZR_[oZR+I+J*s1ZR]
                                        else: I = _r14.start + len(_r14)*_r14.step
                                    else: J = _r10.start + len(_r10)*_r10.step
                                    _j = 240
                                    break
                                break
                            if _j: break
                    break
                if _j:
                    _j = 0; continue
                break
            HR_[oHR+EN+EN*s1HR] = HR_[oHR+EN+EN*s1HR] + TR
            WR_[oWR+EN] = HR_[oHR+EN+EN*s1HR]
            HI_[oHI+EN+EN*s1HI] = HI_[oHI+EN+EN*s1HI] + TI
            WI_[oWI+EN] = HI_[oHI+EN+EN*s1HI]
            EN = ENM1
            continue
        break
    NORM = 0.0
    _r15 = range(1, N + 1)
    for I in _r15:
        _r16 = range(I, N + 1)
        for J in _r16:
            NORM = NORM + abs(HR_[oHR+I+J*s1HR]) + abs(HI_[oHI+I+J*s1HI])
        else: J = _r16.start + len(_r16)*_r16.step
    else: I = _r15.start + len(_r15)*_r15.step
    HR_[oHR+s1HR+1] = NORM
    if N == 1 or NORM == 0.0:
        return
    for NN in range(2, N + 1):
        EN = N + 2 - NN
        XR_[0] = WR_[oWR+EN]
        XI_[0] = WI_[oWI+EN]
        ENM1 = EN - 1
        for II in range(1, ENM1 + 1):
            I = EN - II
            ZZR_[0] = HR_[oHR+I+EN*s1HR]
            ZZI_[0] = HI_[oHI+I+EN*s1HI]
            if I != ENM1:
                IP1 = I + 1
                _r17 = range(IP1, ENM1 + 1)
                for J in _r17:
                    ZZR_[0] = ZZR_[0] + HR_[oHR+I+J*s1HR]*HR_[oHR+J+EN*s1HR] - HI_[oHI+I+J*s1HI]*HI_[oHI+J+EN*s1HI]
                    ZZI_[0] = ZZI_[0] + HR_[oHR+I+J*s1HR]*HI_[oHI+J+EN*s1HI] + HI_[oHI+I+J*s1HI]*HR_[oHR+J+EN*s1HR]
                else: J = _r17.start + len(_r17)*_r17.step
            YR = XR_[0] - WR_[oWR+I]
            YI = XI_[0] - WI_[oWI+I]
            if not (YR != 0.0 or YI != 0.0):
                YR = NORM
                while True:
                    YR = 0.5*YR
                    if NORM + YR > NORM:
                        continue
                    break
                YR = 2.0*YR
            cdiv((ZZR_, 0), (ZZI_, 0), ([YR], 0), ([YI], 0), (HR_, oHR+I+EN*s1HR), (HI_, oHI+I+EN*s1HI))
    ENM1 = N - 1
    _r18 = range(1, ENM1 + 1)
    for I in _r18:
        if not (I >= LOW and I <= IGH):
            IP1 = I + 1
            _r19 = range(IP1, N + 1)
            for J in _r19:
                ZR_[oZR+I+J*s1ZR] = HR_[oHR+I+J*s1HR]
                ZI_[oZI+I+J*s1ZI] = HI_[oHI+I+J*s1HI]
            else: J = _r19.start + len(_r19)*_r19.step
    else: I = _r18.start + len(_r18)*_r18.step
    for JJ in range(LOW, ENM1 + 1):
        J = N + LOW - JJ
        M = min(J - 1, IGH)
        _r20 = range(LOW, IGH + 1)
        for I in _r20:
            ZZR_[0] = ZR_[oZR+I+J*s1ZR]
            ZZI_[0] = ZI_[oZI+I+J*s1ZI]
            for K in range(LOW, M + 1):
                ZZR_[0] = ZZR_[0] + ZR_[oZR+I+K*s1ZR]*HR_[oHR+K+J*s1HR] - ZI_[oZI+I+K*s1ZI]*HI_[oHI+K+J*s1HI]
                ZZI_[0] = ZZI_[0] + ZR_[oZR+I+K*s1ZR]*HI_[oHI+K+J*s1HI] + ZI_[oZI+I+K*s1ZI]*HR_[oHR+K+J*s1HR]
            ZR_[oZR+I+J*s1ZR] = ZZR_[0]
            ZI_[oZI+I+J*s1ZI] = ZZI_[0]
        else: I = _r20.start + len(_r20)*_r20.step
    return
