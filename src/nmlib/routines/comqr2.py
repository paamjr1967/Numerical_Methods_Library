from .cdiv import cdiv
from .csroot import csroot
from .pythag import pythag

def comqr2(_NM, _N, _LOW, _IGH, _ORTR, _ORTI, _HR, _HI, _WR, _WI, _ZR, _ZI, _IERR):
    """Compute the eigenvalues and eigenvectors of a complex upper Hessenberg matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    IERR_, oIERR = _IERR
    XI_ = [0.0]
    XR_ = [0.0]
    ZZI_ = [0.0]
    ZZR_ = [0.0]
    I = J = K = L = M = EN = II = JJ = LL = NN = IP1 = ITN = 0
    ITS = LP1 = ENM1 = IEND = 0
    SI = SR = TI = TR = YI = YR = NORM = S1 = S2 = 0.0
    ORTR_, oORTR_ = _ORTR
    oORTR = oORTR_ - 1
    ORTI_, oORTI_ = _ORTI
    oORTI = oORTI_ - 1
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
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            _r2 = range(1, N + 1)
            for I in _r2:
                _r3 = range(1, N + 1)
                for J in _r3:
                    ZR_[oZR+I+J*s1ZR] = 0.0
                    ZI_[oZI+I+J*s1ZI] = 0.0
                    if I == J:
                        ZR_[oZR+I+J*s1ZR] = 1.0
                else: J = _r3.start + len(_r3)*_r3.step
            else: I = _r2.start + len(_r2)*_r2.step
            IEND = IGH - LOW - 1
            _t4 = IEND
            if _t4 < 0:
                _p1 = 180
                continue
            if _t4 == 0:
                _p1 = 150
                continue
            _p1 = 105
            continue
        if _p1 == 105:
            for II in range(1, IEND + 1):
                I = IGH - II
                if not (ORTR_[oORTR+I] == 0.0 and ORTI_[oORTI+I] == 0.0):
                    if HR_[oHR+I+(I - 1)*s1HR] == 0.0 and HI_[oHI+I+(I - 1)*s1HI] == 0.0:
                        continue
                    NORM = HR_[oHR+I+(I - 1)*s1HR]*ORTR_[oORTR+I] + HI_[oHI+I+(I - 1)*s1HI]*ORTI_[oORTI+I]
                    IP1 = I + 1
                    for K in range(IP1, IGH + 1):
                        ORTR_[oORTR+K] = HR_[oHR+K+(I - 1)*s1HR]
                        ORTI_[oORTI+K] = HI_[oHI+K+(I - 1)*s1HI]
                    _r5 = range(I, IGH + 1)
                    for J in _r5:
                        SR = 0.0
                        SI = 0.0
                        for K in range(I, IGH + 1):
                            SR = SR + ORTR_[oORTR+K]*ZR_[oZR+K+J*s1ZR] + ORTI_[oORTI+K]*ZI_[oZI+K+J*s1ZI]
                            SI = SI + ORTR_[oORTR+K]*ZI_[oZI+K+J*s1ZI] - ORTI_[oORTI+K]*ZR_[oZR+K+J*s1ZR]
                        SR = SR/NORM
                        SI = SI/NORM
                        for K in range(I, IGH + 1):
                            ZR_[oZR+K+J*s1ZR] = ZR_[oZR+K+J*s1ZR] + SR*ORTR_[oORTR+K] - SI*ORTI_[oORTI+K]
                            ZI_[oZI+K+J*s1ZI] = ZI_[oZI+K+J*s1ZI] + SR*ORTI_[oORTI+K] + SI*ORTR_[oORTR+K]
                    else: J = _r5.start + len(_r5)*_r5.step
            _p1 = 150
        if _p1 == 150:
            L = LOW + 1
            _r6 = range(L, IGH + 1)
            for I in _r6:
                LL = min(I + 1, IGH)
                if HI_[oHI+I+(I - 1)*s1HI] != 0.0:
                    NORM = pythag((HR_, oHR+I+(I - 1)*s1HR), (HI_, oHI+I+(I - 1)*s1HI))
                    YR = HR_[oHR+I+(I - 1)*s1HR]/NORM
                    YI = HI_[oHI+I+(I - 1)*s1HI]/NORM
                    HR_[oHR+I+(I - 1)*s1HR] = NORM
                    HI_[oHI+I+(I - 1)*s1HI] = 0.0
                    _r7 = range(I, N + 1)
                    for J in _r7:
                        SI = YR*HI_[oHI+I+J*s1HI] - YI*HR_[oHR+I+J*s1HR]
                        HR_[oHR+I+J*s1HR] = YR*HR_[oHR+I+J*s1HR] + YI*HI_[oHI+I+J*s1HI]
                        HI_[oHI+I+J*s1HI] = SI
                    else: J = _r7.start + len(_r7)*_r7.step
                    _r8 = range(1, LL + 1)
                    for J in _r8:
                        SI = YR*HI_[oHI+J+I*s1HI] + YI*HR_[oHR+J+I*s1HR]
                        HR_[oHR+J+I*s1HR] = YR*HR_[oHR+J+I*s1HR] - YI*HI_[oHI+J+I*s1HI]
                        HI_[oHI+J+I*s1HI] = SI
                    else: J = _r8.start + len(_r8)*_r8.step
                    _r9 = range(LOW, IGH + 1)
                    for J in _r9:
                        SI = YR*ZI_[oZI+J+I*s1ZI] + YI*ZR_[oZR+J+I*s1ZR]
                        ZR_[oZR+J+I*s1ZR] = YR*ZR_[oZR+J+I*s1ZR] - YI*ZI_[oZI+J+I*s1ZI]
                        ZI_[oZI+J+I*s1ZI] = SI
                    else: J = _r9.start + len(_r9)*_r9.step
            else: I = _r6.start + len(_r6)*_r6.step
            _p1 = 180
        if _p1 == 180:
            _r10 = range(1, N + 1)
            for I in _r10:
                if not (I >= LOW and I <= IGH):
                    WR_[oWR+I] = HR_[oHR+I+I*s1HR]
                    WI_[oWI+I] = HI_[oHI+I+I*s1HI]
            else: I = _r10.start + len(_r10)*_r10.step
            EN = IGH
            TR = 0.0
            TI = 0.0
            ITN = 30*N
            while True:
                if not EN < LOW:
                    ITS = 0
                    ENM1 = EN - 1
                    while True:
                        _p11 = 0
                        while True:
                            if _p11 == 0:
                                _r12 = range(LOW, EN + 1)
                                for LL in _r12:
                                    L = EN + LOW - LL
                                    if L == LOW:
                                        _p11 = 300
                                        _j = 300
                                        break
                                    S1 = abs(HR_[oHR+L+(L - 1)*s1HR-1]) + abs(HI_[oHI+L+(L - 1)*s1HI-1]) + abs(HR_[oHR+L+L*s1HR]) + abs(HI_[oHI+L+L*s1HI])
                                    S2 = S1 + abs(HR_[oHR+L+(L - 1)*s1HR])
                                    if S2 == S1:
                                        _p11 = 300
                                        _j = 300
                                        break
                                else: LL = _r12.start + len(_r12)*_r12.step
                                if _j:
                                    _j = 0; continue
                                _p11 = 300
                            if _p11 == 300:
                                if L != EN:
                                    _p13 = 0
                                    while True:
                                        if _p13 == 0:
                                            if ITN == 0:
                                                IERR_[oIERR] = EN
                                                return
                                            if not (ITS == 10 or ITS == 20):
                                                SR = HR_[oHR+EN+EN*s1HR]
                                                SI = HI_[oHI+EN+EN*s1HI]
                                                XR_[0] = HR_[oHR+ENM1+EN*s1HR]*HR_[oHR+EN+ENM1*s1HR]
                                                XI_[0] = HI_[oHI+ENM1+EN*s1HI]*HR_[oHR+EN+ENM1*s1HR]
                                                if XR_[0] == 0.0 and XI_[0] == 0.0:
                                                    _p13 = 340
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
                                                SI = 0.0
                                            _p13 = 340
                                        if _p13 == 340:
                                            _r14 = range(LOW, EN + 1)
                                            for I in _r14:
                                                HR_[oHR+I+I*s1HR] = HR_[oHR+I+I*s1HR] - SR
                                                HI_[oHI+I+I*s1HI] = HI_[oHI+I+I*s1HI] - SI
                                            else: I = _r14.start + len(_r14)*_r14.step
                                            TR = TR + SR
                                            TI = TI + SI
                                            ITS = ITS + 1
                                            ITN = ITN - 1
                                            LP1 = L + 1
                                            _r15 = range(LP1, EN + 1)
                                            for I in _r15:
                                                SR = HR_[oHR+I+(I - 1)*s1HR]
                                                HR_[oHR+I+(I - 1)*s1HR] = 0.0
                                                NORM = pythag(([pythag((HR_, oHR+I+(I - 1)*s1HR-1), (HI_, oHI+I+(I - 1)*s1HI-1))], 0), ([SR], 0))
                                                XR_[0] = HR_[oHR+I+(I - 1)*s1HR-1]/NORM
                                                WR_[oWR+I-1] = XR_[0]
                                                XI_[0] = HI_[oHI+I+(I - 1)*s1HI-1]/NORM
                                                WI_[oWI+I-1] = XI_[0]
                                                HR_[oHR+I+(I - 1)*s1HR-1] = NORM
                                                HI_[oHI+I+(I - 1)*s1HI-1] = 0.0
                                                HI_[oHI+I+(I - 1)*s1HI] = SR/NORM
                                                _r16 = range(I, N + 1)
                                                for J in _r16:
                                                    YR = HR_[oHR+I+J*s1HR-1]
                                                    YI = HI_[oHI+I+J*s1HI-1]
                                                    ZZR_[0] = HR_[oHR+I+J*s1HR]
                                                    ZZI_[0] = HI_[oHI+I+J*s1HI]
                                                    HR_[oHR+I+J*s1HR-1] = XR_[0]*YR + XI_[0]*YI + HI_[oHI+I+(I - 1)*s1HI]*ZZR_[0]
                                                    HI_[oHI+I+J*s1HI-1] = XR_[0]*YI - XI_[0]*YR + HI_[oHI+I+(I - 1)*s1HI]*ZZI_[0]
                                                    HR_[oHR+I+J*s1HR] = XR_[0]*ZZR_[0] - XI_[0]*ZZI_[0] - HI_[oHI+I+(I - 1)*s1HI]*YR
                                                    HI_[oHI+I+J*s1HI] = XR_[0]*ZZI_[0] + XI_[0]*ZZR_[0] - HI_[oHI+I+(I - 1)*s1HI]*YI
                                                else: J = _r16.start + len(_r16)*_r16.step
                                            else: I = _r15.start + len(_r15)*_r15.step
                                            SI = HI_[oHI+EN+EN*s1HI]
                                            if SI != 0.0:
                                                NORM = pythag((HR_, oHR+EN+EN*s1HR), ([SI], 0))
                                                SR = HR_[oHR+EN+EN*s1HR]/NORM
                                                SI = SI/NORM
                                                HR_[oHR+EN+EN*s1HR] = NORM
                                                HI_[oHI+EN+EN*s1HI] = 0.0
                                                if EN == N:
                                                    _p13 = 540
                                                    continue
                                                IP1 = EN + 1
                                                _r17 = range(IP1, N + 1)
                                                for J in _r17:
                                                    YR = HR_[oHR+EN+J*s1HR]
                                                    YI = HI_[oHI+EN+J*s1HI]
                                                    HR_[oHR+EN+J*s1HR] = SR*YR + SI*YI
                                                    HI_[oHI+EN+J*s1HI] = SR*YI - SI*YR
                                                else: J = _r17.start + len(_r17)*_r17.step
                                            _p13 = 540
                                        if _p13 == 540:
                                            _r18 = range(LP1, EN + 1)
                                            for J in _r18:
                                                XR_[0] = WR_[oWR+J-1]
                                                XI_[0] = WI_[oWI+J-1]
                                                _r19 = range(1, J + 1)
                                                for I in _r19:
                                                    YR = HR_[oHR+I+(J - 1)*s1HR]
                                                    YI = 0.0
                                                    ZZR_[0] = HR_[oHR+I+J*s1HR]
                                                    ZZI_[0] = HI_[oHI+I+J*s1HI]
                                                    if I != J:
                                                        YI = HI_[oHI+I+(J - 1)*s1HI]
                                                        HI_[oHI+I+(J - 1)*s1HI] = XR_[0]*YI + XI_[0]*YR + HI_[oHI+J+(J - 1)*s1HI]*ZZI_[0]
                                                    HR_[oHR+I+(J - 1)*s1HR] = XR_[0]*YR - XI_[0]*YI + HI_[oHI+J+(J - 1)*s1HI]*ZZR_[0]
                                                    HR_[oHR+I+J*s1HR] = XR_[0]*ZZR_[0] + XI_[0]*ZZI_[0] - HI_[oHI+J+(J - 1)*s1HI]*YR
                                                    HI_[oHI+I+J*s1HI] = XR_[0]*ZZI_[0] - XI_[0]*ZZR_[0] - HI_[oHI+J+(J - 1)*s1HI]*YI
                                                else: I = _r19.start + len(_r19)*_r19.step
                                                _r20 = range(LOW, IGH + 1)
                                                for I in _r20:
                                                    YR = ZR_[oZR+I+(J - 1)*s1ZR]
                                                    YI = ZI_[oZI+I+(J - 1)*s1ZI]
                                                    ZZR_[0] = ZR_[oZR+I+J*s1ZR]
                                                    ZZI_[0] = ZI_[oZI+I+J*s1ZI]
                                                    ZR_[oZR+I+(J - 1)*s1ZR] = XR_[0]*YR - XI_[0]*YI + HI_[oHI+J+(J - 1)*s1HI]*ZZR_[0]
                                                    ZI_[oZI+I+(J - 1)*s1ZI] = XR_[0]*YI + XI_[0]*YR + HI_[oHI+J+(J - 1)*s1HI]*ZZI_[0]
                                                    ZR_[oZR+I+J*s1ZR] = XR_[0]*ZZR_[0] + XI_[0]*ZZI_[0] - HI_[oHI+J+(J - 1)*s1HI]*YR
                                                    ZI_[oZI+I+J*s1ZI] = XR_[0]*ZZI_[0] - XI_[0]*ZZR_[0] - HI_[oHI+J+(J - 1)*s1HI]*YI
                                                else: I = _r20.start + len(_r20)*_r20.step
                                            else: J = _r18.start + len(_r18)*_r18.step
                                            if SI == 0.0:
                                                _j = 240
                                                break
                                            _r21 = range(1, EN + 1)
                                            for I in _r21:
                                                YR = HR_[oHR+I+EN*s1HR]
                                                YI = HI_[oHI+I+EN*s1HI]
                                                HR_[oHR+I+EN*s1HR] = SR*YR - SI*YI
                                                HI_[oHI+I+EN*s1HI] = SR*YI + SI*YR
                                            else: I = _r21.start + len(_r21)*_r21.step
                                            _r22 = range(LOW, IGH + 1)
                                            for I in _r22:
                                                YR = ZR_[oZR+I+EN*s1ZR]
                                                YI = ZI_[oZI+I+EN*s1ZI]
                                                ZR_[oZR+I+EN*s1ZR] = SR*YR - SI*YI
                                                ZI_[oZI+I+EN*s1ZI] = SR*YI + SI*YR
                                            else: I = _r22.start + len(_r22)*_r22.step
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
            _r23 = range(1, N + 1)
            for I in _r23:
                _r24 = range(I, N + 1)
                for J in _r24:
                    NORM = NORM + abs(HR_[oHR+I+J*s1HR]) + abs(HI_[oHI+I+J*s1HI])
                else: J = _r24.start + len(_r24)*_r24.step
            else: I = _r23.start + len(_r23)*_r23.step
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
                        _r25 = range(IP1, ENM1 + 1)
                        for J in _r25:
                            ZZR_[0] = ZZR_[0] + HR_[oHR+I+J*s1HR]*HR_[oHR+J+EN*s1HR] - HI_[oHI+I+J*s1HI]*HI_[oHI+J+EN*s1HI]
                            ZZI_[0] = ZZI_[0] + HR_[oHR+I+J*s1HR]*HI_[oHI+J+EN*s1HI] + HI_[oHI+I+J*s1HI]*HR_[oHR+J+EN*s1HR]
                        else: J = _r25.start + len(_r25)*_r25.step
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
            _r26 = range(1, ENM1 + 1)
            for I in _r26:
                if not (I >= LOW and I <= IGH):
                    IP1 = I + 1
                    _r27 = range(IP1, N + 1)
                    for J in _r27:
                        ZR_[oZR+I+J*s1ZR] = HR_[oHR+I+J*s1HR]
                        ZI_[oZI+I+J*s1ZI] = HI_[oHI+I+J*s1HI]
                    else: J = _r27.start + len(_r27)*_r27.step
            else: I = _r26.start + len(_r26)*_r26.step
            for JJ in range(LOW, ENM1 + 1):
                J = N + LOW - JJ
                M = min(J - 1, IGH)
                _r28 = range(LOW, IGH + 1)
                for I in _r28:
                    ZZR_[0] = ZR_[oZR+I+J*s1ZR]
                    ZZI_[0] = ZI_[oZI+I+J*s1ZI]
                    for K in range(LOW, M + 1):
                        ZZR_[0] = ZZR_[0] + ZR_[oZR+I+K*s1ZR]*HR_[oHR+K+J*s1HR] - ZI_[oZI+I+K*s1ZI]*HI_[oHI+K+J*s1HI]
                        ZZI_[0] = ZZI_[0] + ZR_[oZR+I+K*s1ZR]*HI_[oHI+K+J*s1HI] + ZI_[oZI+I+K*s1ZI]*HR_[oHR+K+J*s1HR]
                    ZR_[oZR+I+J*s1ZR] = ZZR_[0]
                    ZI_[oZI+I+J*s1ZI] = ZZI_[0]
                else: I = _r28.start + len(_r28)*_r28.step
            return
        break
