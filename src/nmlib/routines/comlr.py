from .cdiv import cdiv
from .csroot import csroot

def comlr(_NM, _N, _LOW, _IGH, _HR, _HI, _WR, _WI, _IERR):
    """Compute the eigenvalues of a complex upper Hessenberg matrix using the modified LR method."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    IERR_, oIERR = _IERR
    XI_ = [0.0]
    XR_ = [0.0]
    ZZI_ = [0.0]
    ZZR_ = [0.0]
    I = J = L = M = EN = LL = MM = IM1 = ITN = ITS = MP1 = ENM1 = 0
    SI = SR = TI = TR = YI = YR = S1 = S2 = 0.0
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
    _j = 0
    IERR_[oIERR] = 0
    for I in range(1, N + 1):
        if not (I >= LOW and I <= IGH):
            WR_[oWR+I] = HR_[oHR+I+I*s1HR]
            WI_[oWI+I] = HI_[oHI+I+I*s1HI]
    EN = IGH
    TR = 0.0
    TI = 0.0
    ITN = 30*N
    while True:
        if EN < LOW:
            return
        ITS = 0
        ENM1 = EN - 1
        while True:
            _p1 = 0
            while True:
                if _p1 == 0:
                    for LL in range(LOW, EN + 1):
                        L = EN + LOW - LL
                        if L == LOW:
                            _p1 = 300
                            _j = 300
                            break
                        S1 = abs(HR_[oHR+L+(L - 1)*s1HR-1]) + abs(HI_[oHI+L+(L - 1)*s1HI-1]) + abs(HR_[oHR+L+L*s1HR]) + abs(HI_[oHI+L+L*s1HI])
                        S2 = S1 + abs(HR_[oHR+L+(L - 1)*s1HR]) + abs(HI_[oHI+L+(L - 1)*s1HI])
                        if S2 == S1:
                            _p1 = 300
                            _j = 300
                            break
                    if _j:
                        _j = 0; continue
                    _p1 = 300
                if _p1 == 300:
                    if L != EN:
                        _p2 = 0
                        while True:
                            if _p2 == 0:
                                if ITN == 0:
                                    IERR_[oIERR] = EN
                                    return
                                if not (ITS == 10 or ITS == 20):
                                    SR = HR_[oHR+EN+EN*s1HR]
                                    SI = HI_[oHI+EN+EN*s1HI]
                                    XR_[0] = HR_[oHR+ENM1+EN*s1HR]*HR_[oHR+EN+ENM1*s1HR] - HI_[oHI+ENM1+EN*s1HI]*HI_[oHI+EN+ENM1*s1HI]
                                    XI_[0] = HR_[oHR+ENM1+EN*s1HR]*HI_[oHI+EN+ENM1*s1HI] + HI_[oHI+ENM1+EN*s1HI]*HR_[oHR+EN+ENM1*s1HR]
                                    if XR_[0] == 0.0 and XI_[0] == 0.0:
                                        _p2 = 340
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
                                _p2 = 340
                            if _p2 == 340:
                                for I in range(LOW, EN + 1):
                                    HR_[oHR+I+I*s1HR] = HR_[oHR+I+I*s1HR] - SR
                                    HI_[oHI+I+I*s1HI] = HI_[oHI+I+I*s1HI] - SI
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
                                        _p2 = 420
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
                                        _p2 = 420
                                        _j = 420
                                        break
                                if _j:
                                    _j = 0; continue
                                _p2 = 420
                            if _p2 == 420:
                                MP1 = M + 1
                                for I in range(MP1, EN + 1):
                                    IM1 = I - 1
                                    XR_[0] = HR_[oHR+IM1+IM1*s1HR]
                                    XI_[0] = HI_[oHI+IM1+IM1*s1HI]
                                    YR = HR_[oHR+I+IM1*s1HR]
                                    YI = HI_[oHI+I+IM1*s1HI]
                                    if not abs(XR_[0]) + abs(XI_[0]) >= abs(YR) + abs(YI):
                                        for J in range(IM1, EN + 1):
                                            ZZR_[0] = HR_[oHR+IM1+J*s1HR]
                                            HR_[oHR+IM1+J*s1HR] = HR_[oHR+I+J*s1HR]
                                            HR_[oHR+I+J*s1HR] = ZZR_[0]
                                            ZZI_[0] = HI_[oHI+IM1+J*s1HI]
                                            HI_[oHI+IM1+J*s1HI] = HI_[oHI+I+J*s1HI]
                                            HI_[oHI+I+J*s1HI] = ZZI_[0]
                                        cdiv((XR_, 0), (XI_, 0), ([YR], 0), ([YI], 0), (ZZR_, 0), (ZZI_, 0))
                                        WR_[oWR+I] = 1.0
                                    else:
                                        cdiv(([YR], 0), ([YI], 0), (XR_, 0), (XI_, 0), (ZZR_, 0), (ZZI_, 0))
                                        WR_[oWR+I] = -1.0
                                    HR_[oHR+I+IM1*s1HR] = ZZR_[0]
                                    HI_[oHI+I+IM1*s1HI] = ZZI_[0]
                                    for J in range(I, EN + 1):
                                        HR_[oHR+I+J*s1HR] = HR_[oHR+I+J*s1HR] - ZZR_[0]*HR_[oHR+IM1+J*s1HR] + ZZI_[0]*HI_[oHI+IM1+J*s1HI]
                                        HI_[oHI+I+J*s1HI] = HI_[oHI+I+J*s1HI] - ZZR_[0]*HI_[oHI+IM1+J*s1HI] - ZZI_[0]*HR_[oHR+IM1+J*s1HR]
                                for J in range(MP1, EN + 1):
                                    XR_[0] = HR_[oHR+J+(J - 1)*s1HR]
                                    XI_[0] = HI_[oHI+J+(J - 1)*s1HI]
                                    HR_[oHR+J+(J - 1)*s1HR] = 0.0
                                    HI_[oHI+J+(J - 1)*s1HI] = 0.0
                                    if not WR_[oWR+J] <= 0.0:
                                        for I in range(L, J + 1):
                                            ZZR_[0] = HR_[oHR+I+(J - 1)*s1HR]
                                            HR_[oHR+I+(J - 1)*s1HR] = HR_[oHR+I+J*s1HR]
                                            HR_[oHR+I+J*s1HR] = ZZR_[0]
                                            ZZI_[0] = HI_[oHI+I+(J - 1)*s1HI]
                                            HI_[oHI+I+(J - 1)*s1HI] = HI_[oHI+I+J*s1HI]
                                            HI_[oHI+I+J*s1HI] = ZZI_[0]
                                    for I in range(L, J + 1):
                                        HR_[oHR+I+(J - 1)*s1HR] = HR_[oHR+I+(J - 1)*s1HR] + XR_[0]*HR_[oHR+I+J*s1HR] - XI_[0]*HI_[oHI+I+J*s1HI]
                                        HI_[oHI+I+(J - 1)*s1HI] = HI_[oHI+I+(J - 1)*s1HI] + XR_[0]*HI_[oHI+I+J*s1HI] + XI_[0]*HR_[oHR+I+J*s1HR]
                                _j = 240
                                break
                            break
                        if _j: break
                break
            if _j:
                _j = 0; continue
            break
        WR_[oWR+EN] = HR_[oHR+EN+EN*s1HR] + TR
        WI_[oWI+EN] = HI_[oHI+EN+EN*s1HI] + TI
        EN = ENM1
        continue
