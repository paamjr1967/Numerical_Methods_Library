from .._rt import sqrt
from .cdiv import cdiv
from .pythag import pythag

def invit(_NM, _N, _A, _WR, _WI, _SELECT, _MM, _M, _Z, _IERR, _RM1, _RV1, _RV2):
    """Compute the eigenvectors of a real upper Hessenberg matrix associated with specified eigenvalues by inverse iteration."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MM = _MM[0][_MM[1]]
    M_, oM = _M
    IERR_, oIERR = _IERR
    I = J = K = L = S = II = IP = MP = NS = N1 = UK = IP1 = 0
    ITS = KM1 = 0
    T = W = X = Y = EPS3 = NORM = NORMV = GROWTO = ILAMBD = RLAMBD = UKROOT = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    WI_, oWI_ = _WI
    oWI = oWI_ - 1
    SELECT_, oSELECT_ = _SELECT
    oSELECT = oSELECT_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    RM1_, oRM1_ = _RM1
    s1RM1 = N
    oRM1 = oRM1_ - s1RM1 - 1
    RV1_, oRV1_ = _RV1
    oRV1 = oRV1_ - 1
    RV2_, oRV2_ = _RV2
    oRV2 = oRV2_ - 1
    _j = 0
    IERR_[oIERR] = 0
    UK = 0
    S = 1
    IP = 0
    N1 = N - 1
    for K in range(1, N + 1):
        if not (WI_[oWI+K] == 0.0 or IP < 0):
            IP = 1
            if SELECT_[oSELECT+K] and SELECT_[oSELECT+K+1]:
                SELECT_[oSELECT+K+1] = False
        if SELECT_[oSELECT+K]:
            _p1 = 0
            while True:
                if _p1 == 0:
                    if WI_[oWI+K] != 0.0:
                        S = S + 1
                    if S > MM:
                        if IERR_[oIERR] != 0:
                            IERR_[oIERR] = IERR_[oIERR] - N
                        if IERR_[oIERR] == 0:
                            IERR_[oIERR] = -(2*N + 1)
                        M_[oM] = S - 1 - abs(IP)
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
                                    if A_[oA+UK+UK*s1A+1] == 0.0:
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
                                    X = 0.0
                                    _r5 = range(MP, UK + 1)
                                    for J in _r5:
                                        X = X + abs(A_[oA+I+J*s1A])
                                    else: J = _r5.start + len(_r5)*_r5.step
                                    if X > NORM:
                                        NORM = X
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
                                IP1 = K + IP
                                WR_[oWR+IP1] = RLAMBD
                            break
                    MP = 1
                    _r7 = range(1, UK + 1)
                    for I in _r7:
                        _r8 = range(MP, UK + 1)
                        for J in _r8:
                            RM1_[oRM1+J+I*s1RM1] = A_[oA+I+J*s1A]
                        else: J = _r8.start + len(_r8)*_r8.step
                        RM1_[oRM1+I+I*s1RM1] = RM1_[oRM1+I+I*s1RM1] - RLAMBD
                        MP = I
                        RV1_[oRV1+I] = EPS3
                    else: I = _r7.start + len(_r7)*_r7.step
                    ITS = 0
                    if ILAMBD != 0.0:
                        _p1 = 520
                        continue
                    if UK != 1:
                        _r9 = range(2, UK + 1)
                        for I in _r9:
                            MP = I - 1
                            if not abs(RM1_[oRM1+MP+I*s1RM1]) <= abs(RM1_[oRM1+MP+MP*s1RM1]):
                                _r10 = range(MP, UK + 1)
                                for J in _r10:
                                    Y = RM1_[oRM1+J+I*s1RM1]
                                    RM1_[oRM1+J+I*s1RM1] = RM1_[oRM1+J+MP*s1RM1]
                                    RM1_[oRM1+J+MP*s1RM1] = Y
                                else: J = _r10.start + len(_r10)*_r10.step
                            if RM1_[oRM1+MP+MP*s1RM1] == 0.0:
                                RM1_[oRM1+MP+MP*s1RM1] = EPS3
                            X = RM1_[oRM1+MP+I*s1RM1]/RM1_[oRM1+MP+MP*s1RM1]
                            if X != 0.0:
                                _r11 = range(I, UK + 1)
                                for J in _r11:
                                    RM1_[oRM1+J+I*s1RM1] = RM1_[oRM1+J+I*s1RM1] - X*RM1_[oRM1+J+MP*s1RM1]
                                else: J = _r11.start + len(_r11)*_r11.step
                        else: I = _r9.start + len(_r9)*_r9.step
                    if RM1_[oRM1+UK+UK*s1RM1] == 0.0:
                        RM1_[oRM1+UK+UK*s1RM1] = EPS3
                    _p1 = 440
                if _p1 == 440:
                    for II in range(1, UK + 1):
                        I = UK + 1 - II
                        Y = RV1_[oRV1+I]
                        if I != UK:
                            IP1 = I + 1
                            _r12 = range(IP1, UK + 1)
                            for J in _r12:
                                Y = Y - RM1_[oRM1+J+I*s1RM1]*RV1_[oRV1+J]
                            else: J = _r12.start + len(_r12)*_r12.step
                        RV1_[oRV1+I] = Y/RM1_[oRM1+I+I*s1RM1]
                    _p1 = 740
                    continue
                if _p1 == 520:
                    NS = N - S
                    Z_[oZ+(S - 1)*s1Z+1] = -ILAMBD
                    Z_[oZ+S*s1Z+1] = 0.0
                    if N != 2:
                        RM1_[oRM1+3*s1RM1+1] = -ILAMBD
                        Z_[oZ+(S - 1)*s1Z+1] = 0.0
                        if N == 3:
                            _p1 = 550
                            continue
                        _r13 = range(4, N + 1)
                        for I in _r13:
                            RM1_[oRM1+I*s1RM1+1] = 0.0
                        else: I = _r13.start + len(_r13)*_r13.step
                    _p1 = 550
                if _p1 == 550:
                    _r14 = range(2, UK + 1)
                    for I in _r14:
                        MP = I - 1
                        W = RM1_[oRM1+MP+I*s1RM1]
                        if I < N:
                            T = RM1_[oRM1+MP+(I + 1)*s1RM1]
                        if I == N:
                            T = Z_[oZ+MP+(S - 1)*s1Z]
                        X = RM1_[oRM1+MP+MP*s1RM1]*RM1_[oRM1+MP+MP*s1RM1] + T*T
                        if not W*W <= X:
                            X = RM1_[oRM1+MP+MP*s1RM1]/W
                            Y = T/W
                            RM1_[oRM1+MP+MP*s1RM1] = W
                            if I < N:
                                RM1_[oRM1+MP+(I + 1)*s1RM1] = 0.0
                            if I == N:
                                Z_[oZ+MP+(S - 1)*s1Z] = 0.0
                            _r15 = range(I, UK + 1)
                            for J in _r15:
                                W = RM1_[oRM1+J+I*s1RM1]
                                RM1_[oRM1+J+I*s1RM1] = RM1_[oRM1+J+MP*s1RM1] - X*W
                                RM1_[oRM1+J+MP*s1RM1] = W
                                if not J < N1:
                                    L = J - NS
                                    Z_[oZ+I+L*s1Z] = Z_[oZ+MP+L*s1Z] - Y*W
                                    Z_[oZ+MP+L*s1Z] = 0.0
                                else:
                                    RM1_[oRM1+I+(J + 2)*s1RM1] = RM1_[oRM1+MP+(J + 2)*s1RM1] - Y*W
                                    RM1_[oRM1+MP+(J + 2)*s1RM1] = 0.0
                            else: J = _r15.start + len(_r15)*_r15.step
                            RM1_[oRM1+I+I*s1RM1] = RM1_[oRM1+I+I*s1RM1] - Y*ILAMBD
                            if not I < N1:
                                L = I - NS
                                Z_[oZ+MP+L*s1Z] = -ILAMBD
                                Z_[oZ+I+L*s1Z] = Z_[oZ+I+L*s1Z] + X*ILAMBD
                                continue
                            RM1_[oRM1+MP+(I + 2)*s1RM1] = -ILAMBD
                            RM1_[oRM1+I+(I + 2)*s1RM1] = RM1_[oRM1+I+(I + 2)*s1RM1] + X*ILAMBD
                        else:
                            if X == 0.0:
                                RM1_[oRM1+MP+MP*s1RM1] = EPS3
                                if I < N:
                                    RM1_[oRM1+MP+(I + 1)*s1RM1] = 0.0
                                if I == N:
                                    Z_[oZ+MP+(S - 1)*s1Z] = 0.0
                                T = 0.0
                                X = EPS3*EPS3
                            W = W/X
                            X = RM1_[oRM1+MP+MP*s1RM1]*W
                            Y = -(T*W)
                            _r16 = range(I, UK + 1)
                            for J in _r16:
                                if not J < N1:
                                    L = J - NS
                                    T = Z_[oZ+MP+L*s1Z]
                                    Z_[oZ+I+L*s1Z] = -(X*T) - Y*RM1_[oRM1+J+MP*s1RM1]
                                else:
                                    T = RM1_[oRM1+MP+(J + 2)*s1RM1]
                                    RM1_[oRM1+I+(J + 2)*s1RM1] = -(X*T) - Y*RM1_[oRM1+J+MP*s1RM1]
                                RM1_[oRM1+J+I*s1RM1] = RM1_[oRM1+J+I*s1RM1] - X*RM1_[oRM1+J+MP*s1RM1] + Y*T
                            else: J = _r16.start + len(_r16)*_r16.step
                            if not I < N1:
                                L = I - NS
                                Z_[oZ+I+L*s1Z] = Z_[oZ+I+L*s1Z] - ILAMBD
                                continue
                            RM1_[oRM1+I+(I + 2)*s1RM1] = RM1_[oRM1+I+(I + 2)*s1RM1] - ILAMBD
                    else: I = _r14.start + len(_r14)*_r14.step
                    if not UK < N1:
                        L = UK - NS
                        T = Z_[oZ+UK+L*s1Z]
                    else:
                        T = RM1_[oRM1+UK+(UK + 2)*s1RM1]
                    if RM1_[oRM1+UK+UK*s1RM1] == 0.0 and T == 0.0:
                        RM1_[oRM1+UK+UK*s1RM1] = EPS3
                    _p1 = 660
                if _p1 == 660:
                    for II in range(1, UK + 1):
                        I = UK + 1 - II
                        X = RV1_[oRV1+I]
                        Y = 0.0
                        if I != UK:
                            IP1 = I + 1
                            _r17 = range(IP1, UK + 1)
                            for J in _r17:
                                if not J < N1:
                                    L = J - NS
                                    T = Z_[oZ+I+L*s1Z]
                                else:
                                    T = RM1_[oRM1+I+(J + 2)*s1RM1]
                                X = X - RM1_[oRM1+J+I*s1RM1]*RV1_[oRV1+J] + T*RV2_[oRV2+J]
                                Y = Y - RM1_[oRM1+J+I*s1RM1]*RV2_[oRV2+J] - T*RV1_[oRV1+J]
                            else: J = _r17.start + len(_r17)*_r17.step
                        if not I < N1:
                            L = I - NS
                            T = Z_[oZ+I+L*s1Z]
                        else:
                            T = RM1_[oRM1+I+(I + 2)*s1RM1]
                        cdiv(([X], 0), ([Y], 0), (RM1_, oRM1+I+I*s1RM1), ([T], 0), (RV1_, oRV1+I), (RV2_, oRV2+I))
                    _p1 = 740
                if _p1 == 740:
                    ITS = ITS + 1
                    NORM = 0.0
                    NORMV = 0.0
                    _r18 = range(1, UK + 1)
                    for I in _r18:
                        if ILAMBD == 0.0:
                            X = abs(RV1_[oRV1+I])
                        if ILAMBD != 0.0:
                            X = pythag((RV1_, oRV1+I), (RV2_, oRV2+I))
                        if not NORMV >= X:
                            NORMV = X
                            J = I
                        NORM = NORM + X
                    else: I = _r18.start + len(_r18)*_r18.step
                    if not NORM < GROWTO:
                        X = RV1_[oRV1+J]
                        if ILAMBD == 0.0:
                            X = 1.0/X
                        if ILAMBD != 0.0:
                            Y = RV2_[oRV2+J]
                        _r19 = range(1, UK + 1)
                        for I in _r19:
                            if ILAMBD == 0.0:
                                Z_[oZ+I+S*s1Z] = RV1_[oRV1+I]*X
                            else:
                                cdiv((RV1_, oRV1+I), (RV2_, oRV2+I), ([X], 0), ([Y], 0), (Z_, oZ+I+(S - 1)*s1Z), (Z_, oZ+I+S*s1Z))
                        else: I = _r19.start + len(_r19)*_r19.step
                        if UK == N:
                            _p1 = 940
                            continue
                        J = UK + 1
                    else:
                        if not ITS >= UK:
                            X = UKROOT
                            Y = EPS3/(X + 1.0)
                            RV1_[oRV1+1] = EPS3
                            _r20 = range(2, UK + 1)
                            for I in _r20:
                                RV1_[oRV1+I] = Y
                            else: I = _r20.start + len(_r20)*_r20.step
                            J = UK - ITS + 1
                            RV1_[oRV1+J] = RV1_[oRV1+J] - EPS3*X
                            if ILAMBD == 0.0:
                                _p1 = 440
                                continue
                            _p1 = 660
                            continue
                        J = 1
                        IERR_[oIERR] = -K
                    _r21 = range(J, N + 1)
                    for I in _r21:
                        Z_[oZ+I+S*s1Z] = 0.0
                        if ILAMBD != 0.0:
                            Z_[oZ+I+(S - 1)*s1Z] = 0.0
                    else: I = _r21.start + len(_r21)*_r21.step
                    _p1 = 940
                if _p1 == 940:
                    S = S + 1
                break
        if IP == -1:
            IP = 0
        if IP == 1:
            IP = -1
    M_[oM] = S - 1 - abs(IP)
    return
