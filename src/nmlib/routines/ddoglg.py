from .._rt import _idiv, sqrt
from .d1mach import d1mach
from .denorm import denorm

ONE = 1.0
ZERO = 0.0

def ddoglg(_N, _R, _LR, _DIAG, _QTB, _DELTA, _X, _WA1, _WA2):
    """Subsidiary to DNSQ and DNSQE"""
    N = _N[0][_N[1]]
    LR = _LR[0][_LR[1]]
    DELTA = _DELTA[0][_DELTA[1]]
    I = J = JJ = JP1 = K = L = 0
    ALPHA = BNORM = EPSMCH = GNORM = QNORM = SGNORM = SUM = TEMP = 0.0
    R_, oR_ = _R
    oR = oR_ - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    QTB_, oQTB_ = _QTB
    oQTB = oQTB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            EPSMCH = d1mach(([4], 0))
            JJ = _idiv(N*(N + 1), 2) + 1
            for K in range(1, N + 1):
                J = N - K + 1
                JP1 = J + 1
                JJ = JJ - K
                L = JJ + 1
                SUM = ZERO
                if not N < JP1:
                    for I in range(JP1, N + 1):
                        SUM = SUM + R_[oR+L]*X_[oX+I]
                        L = L + 1
                TEMP = R_[oR+JJ]
                if TEMP == ZERO:
                    L = J
                    for I in range(1, J + 1):
                        TEMP = max(TEMP, abs(R_[oR+L]))
                        L = L + N - I
                    TEMP = EPSMCH*TEMP
                    if TEMP == ZERO:
                        TEMP = EPSMCH
                X_[oX+J] = (QTB_[oQTB+J] - SUM)/TEMP
            _r2 = range(1, N + 1)
            for J in _r2:
                WA1_[oWA1+J] = ZERO
                WA2_[oWA2+J] = DIAG_[oDIAG+J]*X_[oX+J]
            else: J = _r2.start + len(_r2)*_r2.step
            QNORM = denorm(_N, _WA2)
            if QNORM <= DELTA:
                return
            L = 1
            _r3 = range(1, N + 1)
            for J in _r3:
                TEMP = QTB_[oQTB+J]
                for I in range(J, N + 1):
                    WA1_[oWA1+I] = WA1_[oWA1+I] + R_[oR+L]*TEMP
                    L = L + 1
                WA1_[oWA1+J] = WA1_[oWA1+J]/DIAG_[oDIAG+J]
            else: J = _r3.start + len(_r3)*_r3.step
            GNORM = denorm(_N, _WA1)
            SGNORM = ZERO
            ALPHA = DELTA/QNORM
            if GNORM != ZERO:
                _r4 = range(1, N + 1)
                for J in _r4:
                    WA1_[oWA1+J] = WA1_[oWA1+J]/GNORM/DIAG_[oDIAG+J]
                else: J = _r4.start + len(_r4)*_r4.step
                L = 1
                _r5 = range(1, N + 1)
                for J in _r5:
                    SUM = ZERO
                    for I in range(J, N + 1):
                        SUM = SUM + R_[oR+L]*WA1_[oWA1+I]
                        L = L + 1
                    WA2_[oWA2+J] = SUM
                else: J = _r5.start + len(_r5)*_r5.step
                TEMP = denorm(_N, _WA2)
                SGNORM = GNORM/TEMP/TEMP
                ALPHA = ZERO
                if SGNORM >= DELTA:
                    _p1 = 120
                    continue
                BNORM = denorm(_N, _QTB)
                TEMP = BNORM/GNORM*(BNORM/QNORM)*(SGNORM/DELTA)
                TEMP = TEMP - DELTA/QNORM*(SGNORM/DELTA)**2 + sqrt((TEMP - DELTA/QNORM)**2 + (ONE - (DELTA/QNORM)**2)*(ONE - (SGNORM/DELTA)**2))
                ALPHA = DELTA/QNORM*(ONE - (SGNORM/DELTA)**2)/TEMP
            _p1 = 120
        if _p1 == 120:
            TEMP = (ONE - ALPHA)*min(SGNORM, DELTA)
            _r6 = range(1, N + 1)
            for J in _r6:
                X_[oX+J] = TEMP*WA1_[oWA1+J] + ALPHA*X_[oX+J]
            else: J = _r6.start + len(_r6)*_r6.step
            return
        break
