from .cdiv import cdiv
from .csroot import csroot
from .pythag import pythag

def comqr(_NM, _N, _LOW, _IGH, _HR, _HI, _WR, _WI, _IERR):
    """Compute the eigenvalues of complex upper Hessenberg matrix using the QR method."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    IERR_, oIERR = _IERR
    XI_ = [0.0]
    XR_ = [0.0]
    ZZI_ = [0.0]
    ZZR_ = [0.0]
    I = J = L = EN = LL = ITN = ITS = LP1 = ENM1 = 0
    SI = SR = TI = TR = YI = YR = NORM = S1 = S2 = 0.0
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
    if LOW != IGH:
        L = LOW + 1
        for I in range(L, IGH + 1):
            LL = min(I + 1, IGH)
            if HI_[oHI+I+(I - 1)*s1HI] != 0.0:
                NORM = pythag((HR_, oHR+I+(I - 1)*s1HR), (HI_, oHI+I+(I - 1)*s1HI))
                YR = HR_[oHR+I+(I - 1)*s1HR]/NORM
                YI = HI_[oHI+I+(I - 1)*s1HI]/NORM
                HR_[oHR+I+(I - 1)*s1HR] = NORM
                HI_[oHI+I+(I - 1)*s1HI] = 0.0
                for J in range(I, IGH + 1):
                    SI = YR*HI_[oHI+I+J*s1HI] - YI*HR_[oHR+I+J*s1HR]
                    HR_[oHR+I+J*s1HR] = YR*HR_[oHR+I+J*s1HR] + YI*HI_[oHI+I+J*s1HI]
                    HI_[oHI+I+J*s1HI] = SI
                for J in range(LOW, LL + 1):
                    SI = YR*HI_[oHI+J+I*s1HI] + YI*HR_[oHR+J+I*s1HR]
                    HR_[oHR+J+I*s1HR] = YR*HR_[oHR+J+I*s1HR] - YI*HI_[oHI+J+I*s1HI]
                    HI_[oHI+J+I*s1HI] = SI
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
                    _r2 = range(LOW, EN + 1)
                    for LL in _r2:
                        L = EN + LOW - LL
                        if L == LOW:
                            _p1 = 300
                            _j = 300
                            break
                        S1 = abs(HR_[oHR+L+(L - 1)*s1HR-1]) + abs(HI_[oHI+L+(L - 1)*s1HI-1]) + abs(HR_[oHR+L+L*s1HR]) + abs(HI_[oHI+L+L*s1HI])
                        S2 = S1 + abs(HR_[oHR+L+(L - 1)*s1HR])
                        if S2 == S1:
                            _p1 = 300
                            _j = 300
                            break
                    else: LL = _r2.start + len(_r2)*_r2.step
                    if _j:
                        _j = 0; continue
                    _p1 = 300
                if _p1 == 300:
                    if L != EN:
                        _p3 = 0
                        while True:
                            if _p3 == 0:
                                if ITN == 0:
                                    IERR_[oIERR] = EN
                                    return
                                if not (ITS == 10 or ITS == 20):
                                    SR = HR_[oHR+EN+EN*s1HR]
                                    SI = HI_[oHI+EN+EN*s1HI]
                                    XR_[0] = HR_[oHR+ENM1+EN*s1HR]*HR_[oHR+EN+ENM1*s1HR]
                                    XI_[0] = HI_[oHI+ENM1+EN*s1HI]*HR_[oHR+EN+ENM1*s1HR]
                                    if XR_[0] == 0.0 and XI_[0] == 0.0:
                                        _p3 = 340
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
                                _p3 = 340
                            if _p3 == 340:
                                for I in range(LOW, EN + 1):
                                    HR_[oHR+I+I*s1HR] = HR_[oHR+I+I*s1HR] - SR
                                    HI_[oHI+I+I*s1HI] = HI_[oHI+I+I*s1HI] - SI
                                TR = TR + SR
                                TI = TI + SI
                                ITS = ITS + 1
                                ITN = ITN - 1
                                LP1 = L + 1
                                for I in range(LP1, EN + 1):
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
                                    for J in range(I, EN + 1):
                                        YR = HR_[oHR+I+J*s1HR-1]
                                        YI = HI_[oHI+I+J*s1HI-1]
                                        ZZR_[0] = HR_[oHR+I+J*s1HR]
                                        ZZI_[0] = HI_[oHI+I+J*s1HI]
                                        HR_[oHR+I+J*s1HR-1] = XR_[0]*YR + XI_[0]*YI + HI_[oHI+I+(I - 1)*s1HI]*ZZR_[0]
                                        HI_[oHI+I+J*s1HI-1] = XR_[0]*YI - XI_[0]*YR + HI_[oHI+I+(I - 1)*s1HI]*ZZI_[0]
                                        HR_[oHR+I+J*s1HR] = XR_[0]*ZZR_[0] - XI_[0]*ZZI_[0] - HI_[oHI+I+(I - 1)*s1HI]*YR
                                        HI_[oHI+I+J*s1HI] = XR_[0]*ZZI_[0] + XI_[0]*ZZR_[0] - HI_[oHI+I+(I - 1)*s1HI]*YI
                                SI = HI_[oHI+EN+EN*s1HI]
                                if SI != 0.0:
                                    NORM = pythag((HR_, oHR+EN+EN*s1HR), ([SI], 0))
                                    SR = HR_[oHR+EN+EN*s1HR]/NORM
                                    SI = SI/NORM
                                    HR_[oHR+EN+EN*s1HR] = NORM
                                    HI_[oHI+EN+EN*s1HI] = 0.0
                                for J in range(LP1, EN + 1):
                                    XR_[0] = WR_[oWR+J-1]
                                    XI_[0] = WI_[oWI+J-1]
                                    for I in range(L, J + 1):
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
                                if SI == 0.0:
                                    _j = 240
                                    break
                                for I in range(L, EN + 1):
                                    YR = HR_[oHR+I+EN*s1HR]
                                    YI = HI_[oHI+I+EN*s1HI]
                                    HR_[oHR+I+EN*s1HR] = SR*YR - SI*YI
                                    HI_[oHI+I+EN*s1HI] = SR*YI + SI*YR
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
