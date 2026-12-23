from .._rt import sqrt
from .cdiv import cdiv
from .pythag import pythag

def cinvit(_NM, _N, _AR, _AI, _WR, _WI, _SELECT, _MM, _M, _ZR, _ZI, _IERR, _RM1, _RM2, _RV1, _RV2):
    """Compute the eigenvectors of a complex upper Hessenberg associated with specified eigenvalues using inverse iteration."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MM = _MM[0][_MM[1]]
    M_, oM = _M
    IERR_, oIERR = _IERR
    X_ = [0.0]
    Y_ = [0.0]
    I = J = K = S = II = MP = UK = IP1 = ITS = KM1 = 0
    EPS3 = NORM = NORMV = GROWTO = ILAMBD = RLAMBD = UKROOT = 0.0
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    WI_, oWI_ = _WI
    oWI = oWI_ - 1
    SELECT_, oSELECT_ = _SELECT
    oSELECT = oSELECT_ - 1
    ZR_, oZR_ = _ZR
    s1ZR = NM
    oZR = oZR_ - s1ZR - 1
    ZI_, oZI_ = _ZI
    s1ZI = NM
    oZI = oZI_ - s1ZI - 1
    RM1_, oRM1_ = _RM1
    s1RM1 = N
    oRM1 = oRM1_ - s1RM1 - 1
    RM2_, oRM2_ = _RM2
    s1RM2 = N
    oRM2 = oRM2_ - s1RM2 - 1
    RV1_, oRV1_ = _RV1
    oRV1 = oRV1_ - 1
    RV2_, oRV2_ = _RV2
    oRV2 = oRV2_ - 1
    _j = 0
    IERR_[oIERR] = 0
    UK = 0
    S = 1
    for K in range(1, N + 1):
        if SELECT_[oSELECT+K]:
            _p1 = 0
            while True:
                if _p1 == 0:
                    if S > MM:
                        if IERR_[oIERR] != 0:
                            IERR_[oIERR] = IERR_[oIERR] - N
                        if IERR_[oIERR] == 0:
                            IERR_[oIERR] = -(2*N + 1)
                        M_[oM] = S - 1
                        return
                    if not UK >= K:
                        _p2 = 0
                        while True:
                            if _p2 == 0:
                                _r3 = range(K, N + 1)
                                for UK in _r3:
                                    if UK == N:
                                        _p2 = 140
                                        _j = 140
                                        break
                                    if AR_[oAR+UK+UK*s1AR+1] == 0.0 and AI_[oAI+UK+UK*s1AI+1] == 0.0:
                                        _p2 = 140
                                        _j = 140
                                        break
                                else: UK = _r3.start + len(_r3)*_r3.step
                                if _j:
                                    _j = 0; continue
                                _p2 = 140
                            if _p2 == 140:
                                NORM = 0.0
                                MP = 1
                                _r4 = range(1, UK + 1)
                                for I in _r4:
                                    X_[0] = 0.0
                                    _r5 = range(MP, UK + 1)
                                    for J in _r5:
                                        X_[0] = X_[0] + pythag((AR_, oAR+I+J*s1AR), (AI_, oAI+I+J*s1AI))
                                    else: J = _r5.start + len(_r5)*_r5.step
                                    if X_[0] > NORM:
                                        NORM = X_[0]
                                    MP = I
                                else: I = _r4.start + len(_r4)*_r4.step
                                if NORM == 0.0:
                                    NORM = 1.0
                                EPS3 = NORM
                                while True:
                                    EPS3 = 0.5*EPS3
                                    if NORM + EPS3 > NORM:
                                        continue
                                    break
                                EPS3 = 2.0*EPS3
                                UKROOT = sqrt(float(UK))
                                GROWTO = 0.1/UKROOT
                            break
                    RLAMBD = WR_[oWR+K]
                    ILAMBD = WI_[oWI+K]
                    if K != 1:
                        _p6 = 0
                        while True:
                            if _p6 == 0:
                                KM1 = K - 1
                                _p6 = 240
                                continue
                            if _p6 == 220:
                                RLAMBD = RLAMBD + EPS3
                                _p6 = 240
                            if _p6 == 240:
                                for II in range(1, KM1 + 1):
                                    I = K - II
                                    if SELECT_[oSELECT+I] and abs(WR_[oWR+I] - RLAMBD) < EPS3 and abs(WI_[oWI+I] - ILAMBD) < EPS3:
                                        _p6 = 220
                                        _j = 220
                                        break
                                if _j:
                                    _j = 0; continue
                                WR_[oWR+K] = RLAMBD
                            break
                    MP = 1
                    _r7 = range(1, UK + 1)
                    for I in _r7:
                        _r8 = range(MP, UK + 1)
                        for J in _r8:
                            RM1_[oRM1+I+J*s1RM1] = AR_[oAR+I+J*s1AR]
                            RM2_[oRM2+I+J*s1RM2] = AI_[oAI+I+J*s1AI]
                        else: J = _r8.start + len(_r8)*_r8.step
                        RM1_[oRM1+I+I*s1RM1] = RM1_[oRM1+I+I*s1RM1] - RLAMBD
                        RM2_[oRM2+I+I*s1RM2] = RM2_[oRM2+I+I*s1RM2] - ILAMBD
                        MP = I
                        RV1_[oRV1+I] = EPS3
                    else: I = _r7.start + len(_r7)*_r7.step
                    if UK != 1:
                        _r9 = range(2, UK + 1)
                        for I in _r9:
                            MP = I - 1
                            if not pythag((RM1_, oRM1+I+MP*s1RM1), (RM2_, oRM2+I+MP*s1RM2)) <= pythag((RM1_, oRM1+MP+MP*s1RM1), (RM2_, oRM2+MP+MP*s1RM2)):
                                _r10 = range(MP, UK + 1)
                                for J in _r10:
                                    Y_[0] = RM1_[oRM1+I+J*s1RM1]
                                    RM1_[oRM1+I+J*s1RM1] = RM1_[oRM1+MP+J*s1RM1]
                                    RM1_[oRM1+MP+J*s1RM1] = Y_[0]
                                    Y_[0] = RM2_[oRM2+I+J*s1RM2]
                                    RM2_[oRM2+I+J*s1RM2] = RM2_[oRM2+MP+J*s1RM2]
                                    RM2_[oRM2+MP+J*s1RM2] = Y_[0]
                                else: J = _r10.start + len(_r10)*_r10.step
                            if RM1_[oRM1+MP+MP*s1RM1] == 0.0 and RM2_[oRM2+MP+MP*s1RM2] == 0.0:
                                RM1_[oRM1+MP+MP*s1RM1] = EPS3
                            cdiv((RM1_, oRM1+I+MP*s1RM1), (RM2_, oRM2+I+MP*s1RM2), (RM1_, oRM1+MP+MP*s1RM1), (RM2_, oRM2+MP+MP*s1RM2), (X_, 0), (Y_, 0))
                            if not (X_[0] == 0.0 and Y_[0] == 0.0):
                                _r11 = range(I, UK + 1)
                                for J in _r11:
                                    RM1_[oRM1+I+J*s1RM1] = RM1_[oRM1+I+J*s1RM1] - X_[0]*RM1_[oRM1+MP+J*s1RM1] + Y_[0]*RM2_[oRM2+MP+J*s1RM2]
                                    RM2_[oRM2+I+J*s1RM2] = RM2_[oRM2+I+J*s1RM2] - X_[0]*RM2_[oRM2+MP+J*s1RM2] - Y_[0]*RM1_[oRM1+MP+J*s1RM1]
                                else: J = _r11.start + len(_r11)*_r11.step
                        else: I = _r9.start + len(_r9)*_r9.step
                    if RM1_[oRM1+UK+UK*s1RM1] == 0.0 and RM2_[oRM2+UK+UK*s1RM2] == 0.0:
                        RM1_[oRM1+UK+UK*s1RM1] = EPS3
                    ITS = 0
                    while True:
                        for II in range(1, UK + 1):
                            I = UK + 1 - II
                            X_[0] = RV1_[oRV1+I]
                            Y_[0] = 0.0
                            if I != UK:
                                IP1 = I + 1
                                _r12 = range(IP1, UK + 1)
                                for J in _r12:
                                    X_[0] = X_[0] - RM1_[oRM1+I+J*s1RM1]*RV1_[oRV1+J] + RM2_[oRM2+I+J*s1RM2]*RV2_[oRV2+J]
                                    Y_[0] = Y_[0] - RM1_[oRM1+I+J*s1RM1]*RV2_[oRV2+J] - RM2_[oRM2+I+J*s1RM2]*RV1_[oRV1+J]
                                else: J = _r12.start + len(_r12)*_r12.step
                            cdiv((X_, 0), (Y_, 0), (RM1_, oRM1+I+I*s1RM1), (RM2_, oRM2+I+I*s1RM2), (RV1_, oRV1+I), (RV2_, oRV2+I))
                        ITS = ITS + 1
                        NORM = 0.0
                        NORMV = 0.0
                        _r13 = range(1, UK + 1)
                        for I in _r13:
                            X_[0] = pythag((RV1_, oRV1+I), (RV2_, oRV2+I))
                            if not NORMV >= X_[0]:
                                NORMV = X_[0]
                                J = I
                            NORM = NORM + X_[0]
                        else: I = _r13.start + len(_r13)*_r13.step
                        if not NORM < GROWTO:
                            X_[0] = RV1_[oRV1+J]
                            Y_[0] = RV2_[oRV2+J]
                            _r14 = range(1, UK + 1)
                            for I in _r14:
                                cdiv((RV1_, oRV1+I), (RV2_, oRV2+I), (X_, 0), (Y_, 0), (ZR_, oZR+I+S*s1ZR), (ZI_, oZI+I+S*s1ZI))
                            else: I = _r14.start + len(_r14)*_r14.step
                            if UK == N:
                                _p1 = 940
                                _j = 940
                                break
                            J = UK + 1
                        else:
                            if not ITS >= UK:
                                X_[0] = UKROOT
                                Y_[0] = EPS3/(X_[0] + 1.0)
                                RV1_[oRV1+1] = EPS3
                                _r15 = range(2, UK + 1)
                                for I in _r15:
                                    RV1_[oRV1+I] = Y_[0]
                                else: I = _r15.start + len(_r15)*_r15.step
                                J = UK - ITS + 1
                                RV1_[oRV1+J] = RV1_[oRV1+J] - EPS3*X_[0]
                                continue
                            J = 1
                            IERR_[oIERR] = -K
                        break
                    if _j:
                        _j = 0; continue
                    _r16 = range(J, N + 1)
                    for I in _r16:
                        ZR_[oZR+I+S*s1ZR] = 0.0
                        ZI_[oZI+I+S*s1ZI] = 0.0
                    else: I = _r16.start + len(_r16)*_r16.step
                    _p1 = 940
                if _p1 == 940:
                    S = S + 1
                break
    M_[oM] = S - 1
    return
