from .._rt import sqrt
from .d1mach import d1mach
from .denorm import denorm
from .dqrslv import dqrslv

P1 = 0.1
P001 = 0.001
ZERO = 0.0

def dmpar(_N, _R, _LDR, _IPVT, _DIAG, _QTB, _DELTA, _PAR, _X, _SIGMA, _WA1, _WA2):
    """Subsidiary to DNLS1 and DNLS1E"""
    N = _N[0][_N[1]]
    LDR = _LDR[0][_LDR[1]]
    DELTA = _DELTA[0][_DELTA[1]]
    PAR_, oPAR = _PAR
    I = ITER = J = JM1 = JP1 = K = L = NSING = 0
    DXNORM = DWARF = FP = GNORM = PARC = PARL = PARU = SUM = TEMP = 0.0
    R_, oR_ = _R
    s1R = LDR
    oR = oR_ - s1R - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    QTB_, oQTB_ = _QTB
    oQTB = oQTB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    SIGMA_, oSIGMA_ = _SIGMA
    oSIGMA = oSIGMA_ - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            DWARF = d1mach(([1], 0))
            NSING = N
            _r2 = range(1, N + 1)
            for J in _r2:
                WA1_[oWA1+J] = QTB_[oQTB+J]
                if R_[oR+J+J*s1R] == ZERO and NSING == N:
                    NSING = J - 1
                if NSING < N:
                    WA1_[oWA1+J] = ZERO
            else: J = _r2.start + len(_r2)*_r2.step
            if not NSING < 1:
                for K in range(1, NSING + 1):
                    J = NSING - K + 1
                    WA1_[oWA1+J] = WA1_[oWA1+J]/R_[oR+J+J*s1R]
                    TEMP = WA1_[oWA1+J]
                    JM1 = J - 1
                    if not JM1 < 1:
                        for I in range(1, JM1 + 1):
                            WA1_[oWA1+I] = WA1_[oWA1+I] - R_[oR+I+J*s1R]*TEMP
            _r3 = range(1, N + 1)
            for J in _r3:
                L = IPVT_[oIPVT+J]
                X_[oX+L] = WA1_[oWA1+J]
            else: J = _r3.start + len(_r3)*_r3.step
            ITER = 0
            _r4 = range(1, N + 1)
            for J in _r4:
                WA2_[oWA2+J] = DIAG_[oDIAG+J]*X_[oX+J]
            else: J = _r4.start + len(_r4)*_r4.step
            DXNORM = denorm(_N, _WA2)
            FP = DXNORM - DELTA
            if not FP <= P1*DELTA:
                PARL = ZERO
                if not NSING < N:
                    _r5 = range(1, N + 1)
                    for J in _r5:
                        L = IPVT_[oIPVT+J]
                        WA1_[oWA1+J] = DIAG_[oDIAG+L]*(WA2_[oWA2+L]/DXNORM)
                    else: J = _r5.start + len(_r5)*_r5.step
                    _r6 = range(1, N + 1)
                    for J in _r6:
                        SUM = ZERO
                        JM1 = J - 1
                        if not JM1 < 1:
                            for I in range(1, JM1 + 1):
                                SUM = SUM + R_[oR+I+J*s1R]*WA1_[oWA1+I]
                        WA1_[oWA1+J] = (WA1_[oWA1+J] - SUM)/R_[oR+J+J*s1R]
                    else: J = _r6.start + len(_r6)*_r6.step
                    TEMP = denorm(_N, _WA1)
                    PARL = FP/DELTA/TEMP/TEMP
                _r7 = range(1, N + 1)
                for J in _r7:
                    SUM = ZERO
                    for I in range(1, J + 1):
                        SUM = SUM + R_[oR+I+J*s1R]*QTB_[oQTB+I]
                    L = IPVT_[oIPVT+J]
                    WA1_[oWA1+J] = SUM/DIAG_[oDIAG+L]
                else: J = _r7.start + len(_r7)*_r7.step
                GNORM = denorm(_N, _WA1)
                PARU = GNORM/DELTA
                if PARU == ZERO:
                    PARU = DWARF/min(DELTA, P1)
                PAR_[oPAR] = max(PAR_[oPAR], PARL)
                PAR_[oPAR] = min(PAR_[oPAR], PARU)
                if PAR_[oPAR] == ZERO:
                    PAR_[oPAR] = GNORM/DXNORM
                while True:
                    ITER = ITER + 1
                    if PAR_[oPAR] == ZERO:
                        PAR_[oPAR] = max(DWARF, P001*PARU)
                    TEMP = sqrt(PAR_[oPAR])
                    _r8 = range(1, N + 1)
                    for J in _r8:
                        WA1_[oWA1+J] = TEMP*DIAG_[oDIAG+J]
                    else: J = _r8.start + len(_r8)*_r8.step
                    dqrslv(_N, _R, _LDR, _IPVT, _WA1, _QTB, _X, _SIGMA, _WA2)
                    _r9 = range(1, N + 1)
                    for J in _r9:
                        WA2_[oWA2+J] = DIAG_[oDIAG+J]*X_[oX+J]
                    else: J = _r9.start + len(_r9)*_r9.step
                    DXNORM = denorm(_N, _WA2)
                    TEMP = FP
                    FP = DXNORM - DELTA
                    if abs(FP) <= P1*DELTA or PARL == ZERO and FP <= TEMP and TEMP < ZERO or ITER == 10:
                        _p1 = 220
                        _j = 220
                        break
                    _r10 = range(1, N + 1)
                    for J in _r10:
                        L = IPVT_[oIPVT+J]
                        WA1_[oWA1+J] = DIAG_[oDIAG+L]*(WA2_[oWA2+L]/DXNORM)
                    else: J = _r10.start + len(_r10)*_r10.step
                    _r11 = range(1, N + 1)
                    for J in _r11:
                        WA1_[oWA1+J] = WA1_[oWA1+J]/SIGMA_[oSIGMA+J]
                        TEMP = WA1_[oWA1+J]
                        JP1 = J + 1
                        if not N < JP1:
                            for I in range(JP1, N + 1):
                                WA1_[oWA1+I] = WA1_[oWA1+I] - R_[oR+I+J*s1R]*TEMP
                    else: J = _r11.start + len(_r11)*_r11.step
                    TEMP = denorm(_N, _WA1)
                    PARC = FP/DELTA/TEMP/TEMP
                    if FP > ZERO:
                        PARL = max(PARL, PAR_[oPAR])
                    if FP < ZERO:
                        PARU = min(PARU, PAR_[oPAR])
                    PAR_[oPAR] = max(PARL, PAR_[oPAR] + PARC)
                    continue
                if _j:
                    _j = 0; continue
            _p1 = 220
        if _p1 == 220:
            if ITER == 0:
                PAR_[oPAR] = ZERO
            return
        break
