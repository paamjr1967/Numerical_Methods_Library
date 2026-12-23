from .._rt import _sign, sqrt
from .cdiv import cdiv

def hqr2(_NM, _N, _LOW, _IGH, _H, _WR, _WI, _Z, _IERR):
    """Compute the eigenvalues and eigenvectors of a real upper Hessenberg matrix using QR method."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    IERR_, oIERR = _IERR
    I = J = K = L = M = EN = II = JJ = LL = MM = NA = NN = 0
    ITN = ITS = MP2 = ENM2 = 0
    P = Q = R = S = T = W = X = Y = RA = SA = VI = VR = 0.0
    ZZ = NORM = S1 = S2 = 0.0
    NOTLAS = False
    H_, oH_ = _H
    s1H = NM
    oH = oH_ - s1H - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    WI_, oWI_ = _WI
    oWI = oWI_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _j = 0
    IERR_[oIERR] = 0
    NORM = 0.0
    K = 1
    _r1 = range(1, N + 1)
    for I in _r1:
        _r2 = range(K, N + 1)
        for J in _r2:
            NORM = NORM + abs(H_[oH+I+J*s1H])
        else: J = _r2.start + len(_r2)*_r2.step
        K = I
        if not (I >= LOW and I <= IGH):
            WR_[oWR+I] = H_[oH+I+I*s1H]
            WI_[oWI+I] = 0.0
    else: I = _r1.start + len(_r1)*_r1.step
    EN = IGH
    T = 0.0
    ITN = 30*N
    while True:
        if not EN < LOW:
            _p3 = 0
            while True:
                if _p3 == 0:
                    ITS = 0
                    NA = EN - 1
                    ENM2 = NA - 1
                    while True:
                        _p4 = 0
                        while True:
                            if _p4 == 0:
                                for LL in range(LOW, EN + 1):
                                    L = EN + LOW - LL
                                    if L == LOW:
                                        _p4 = 100
                                        _j = 100
                                        break
                                    S = abs(H_[oH+L+(L - 1)*s1H-1]) + abs(H_[oH+L+L*s1H])
                                    if S == 0.0:
                                        S = NORM
                                    S2 = S + abs(H_[oH+L+(L - 1)*s1H])
                                    if S2 == S:
                                        _p4 = 100
                                        _j = 100
                                        break
                                if _j:
                                    _j = 0; continue
                                _p4 = 100
                            if _p4 == 100:
                                X = H_[oH+EN+EN*s1H]
                                if L != EN:
                                    _p5 = 0
                                    while True:
                                        if _p5 == 0:
                                            Y = H_[oH+NA+NA*s1H]
                                            W = H_[oH+EN+NA*s1H]*H_[oH+NA+EN*s1H]
                                            if L == NA:
                                                _p3 = 280
                                                _j = 280
                                                break
                                            if ITN == 0:
                                                IERR_[oIERR] = EN
                                                return
                                            if not (ITS != 10 and ITS != 20):
                                                T = T + X
                                                _r6 = range(LOW, EN + 1)
                                                for I in _r6:
                                                    H_[oH+I+I*s1H] = H_[oH+I+I*s1H] - X
                                                else: I = _r6.start + len(_r6)*_r6.step
                                                S = abs(H_[oH+EN+NA*s1H]) + abs(H_[oH+NA+ENM2*s1H])
                                                X = 0.75*S
                                                Y = X
                                                W = -(0.4375*S*S)
                                            ITS = ITS + 1
                                            ITN = ITN - 1
                                            for MM in range(L, ENM2 + 1):
                                                M = ENM2 + L - MM
                                                ZZ = H_[oH+M+M*s1H]
                                                R = X - ZZ
                                                S = Y - ZZ
                                                P = (R*S - W)/H_[oH+M+M*s1H+1] + H_[oH+M+(M + 1)*s1H]
                                                Q = H_[oH+M+(M + 1)*s1H+1] - ZZ - R - S
                                                R = H_[oH+M+(M + 1)*s1H+2]
                                                S = abs(P) + abs(Q) + abs(R)
                                                P = P/S
                                                Q = Q/S
                                                R = R/S
                                                if M == L:
                                                    _p5 = 150
                                                    _j = 150
                                                    break
                                                S1 = abs(P)*(abs(H_[oH+M+(M - 1)*s1H-1]) + abs(ZZ) + abs(H_[oH+M+(M + 1)*s1H+1]))
                                                S2 = S1 + abs(H_[oH+M+(M - 1)*s1H])*(abs(Q) + abs(R))
                                                if S2 == S1:
                                                    _p5 = 150
                                                    _j = 150
                                                    break
                                            if _j:
                                                _j = 0; continue
                                            _p5 = 150
                                        if _p5 == 150:
                                            MP2 = M + 2
                                            _r7 = range(MP2, EN + 1)
                                            for I in _r7:
                                                H_[oH+I+(I - 2)*s1H] = 0.0
                                                if I != MP2:
                                                    H_[oH+I+(I - 3)*s1H] = 0.0
                                            else: I = _r7.start + len(_r7)*_r7.step
                                            _r8 = range(M, NA + 1)
                                            for K in _r8:
                                                NOTLAS = K != NA
                                                if K != M:
                                                    P = H_[oH+K+(K - 1)*s1H]
                                                    Q = H_[oH+K+(K - 1)*s1H+1]
                                                    R = 0.0
                                                    if NOTLAS:
                                                        R = H_[oH+K+(K - 1)*s1H+2]
                                                    X = abs(P) + abs(Q) + abs(R)
                                                    if X == 0.0:
                                                        continue
                                                    P = P/X
                                                    Q = Q/X
                                                    R = R/X
                                                S = _sign(sqrt(P*P + Q*Q + R*R), P)
                                                if K != M:
                                                    H_[oH+K+(K - 1)*s1H] = -(S*X)
                                                else:
                                                    if L != M:
                                                        H_[oH+K+(K - 1)*s1H] = -H_[oH+K+(K - 1)*s1H]
                                                P = P + S
                                                X = P/S
                                                Y = Q/S
                                                ZZ = R/S
                                                Q = Q/P
                                                R = R/P
                                                _r9 = range(K, N + 1)
                                                for J in _r9:
                                                    P = H_[oH+K+J*s1H] + Q*H_[oH+K+J*s1H+1]
                                                    if NOTLAS:
                                                        P = P + R*H_[oH+K+J*s1H+2]
                                                        H_[oH+K+J*s1H+2] = H_[oH+K+J*s1H+2] - P*ZZ
                                                    H_[oH+K+J*s1H+1] = H_[oH+K+J*s1H+1] - P*Y
                                                    H_[oH+K+J*s1H] = H_[oH+K+J*s1H] - P*X
                                                else: J = _r9.start + len(_r9)*_r9.step
                                                J = min(EN, K + 3)
                                                _r10 = range(1, J + 1)
                                                for I in _r10:
                                                    P = X*H_[oH+I+K*s1H] + Y*H_[oH+I+(K + 1)*s1H]
                                                    if NOTLAS:
                                                        P = P + ZZ*H_[oH+I+(K + 2)*s1H]
                                                        H_[oH+I+(K + 2)*s1H] = H_[oH+I+(K + 2)*s1H] - P*R
                                                    H_[oH+I+(K + 1)*s1H] = H_[oH+I+(K + 1)*s1H] - P*Q
                                                    H_[oH+I+K*s1H] = H_[oH+I+K*s1H] - P
                                                else: I = _r10.start + len(_r10)*_r10.step
                                                _r11 = range(LOW, IGH + 1)
                                                for I in _r11:
                                                    P = X*Z_[oZ+I+K*s1Z] + Y*Z_[oZ+I+(K + 1)*s1Z]
                                                    if NOTLAS:
                                                        P = P + ZZ*Z_[oZ+I+(K + 2)*s1Z]
                                                        Z_[oZ+I+(K + 2)*s1Z] = Z_[oZ+I+(K + 2)*s1Z] - P*R
                                                    Z_[oZ+I+(K + 1)*s1Z] = Z_[oZ+I+(K + 1)*s1Z] - P*Q
                                                    Z_[oZ+I+K*s1Z] = Z_[oZ+I+K*s1Z] - P
                                                else: I = _r11.start + len(_r11)*_r11.step
                                            else: K = _r8.start + len(_r8)*_r8.step
                                            _j = 70
                                            break
                                        break
                                    if _j: break
                            break
                        if _j in (70,):
                            _j = 0; continue
                        if _j: break
                        break
                    if _j:
                        _j = 0; continue
                    H_[oH+EN+EN*s1H] = X + T
                    WR_[oWR+EN] = H_[oH+EN+EN*s1H]
                    WI_[oWI+EN] = 0.0
                    EN = NA
                    _j = 60
                    break
                if _p3 == 280:
                    P = (Y - X)/2.0
                    Q = P*P + W
                    ZZ = sqrt(abs(Q))
                    H_[oH+EN+EN*s1H] = X + T
                    X = H_[oH+EN+EN*s1H]
                    H_[oH+NA+NA*s1H] = Y + T
                    if not Q < 0.0:
                        ZZ = P + _sign(ZZ, P)
                        WR_[oWR+NA] = X + ZZ
                        WR_[oWR+EN] = WR_[oWR+NA]
                        if ZZ != 0.0:
                            WR_[oWR+EN] = X - W/ZZ
                        WI_[oWI+NA] = 0.0
                        WI_[oWI+EN] = 0.0
                        X = H_[oH+EN+NA*s1H]
                        S = abs(X) + abs(ZZ)
                        P = X/S
                        Q = ZZ/S
                        R = sqrt(P*P + Q*Q)
                        P = P/R
                        Q = Q/R
                        _r12 = range(NA, N + 1)
                        for J in _r12:
                            ZZ = H_[oH+NA+J*s1H]
                            H_[oH+NA+J*s1H] = Q*ZZ + P*H_[oH+EN+J*s1H]
                            H_[oH+EN+J*s1H] = Q*H_[oH+EN+J*s1H] - P*ZZ
                        else: J = _r12.start + len(_r12)*_r12.step
                        _r13 = range(1, EN + 1)
                        for I in _r13:
                            ZZ = H_[oH+I+NA*s1H]
                            H_[oH+I+NA*s1H] = Q*ZZ + P*H_[oH+I+EN*s1H]
                            H_[oH+I+EN*s1H] = Q*H_[oH+I+EN*s1H] - P*ZZ
                        else: I = _r13.start + len(_r13)*_r13.step
                        _r14 = range(LOW, IGH + 1)
                        for I in _r14:
                            ZZ = Z_[oZ+I+NA*s1Z]
                            Z_[oZ+I+NA*s1Z] = Q*ZZ + P*Z_[oZ+I+EN*s1Z]
                            Z_[oZ+I+EN*s1Z] = Q*Z_[oZ+I+EN*s1Z] - P*ZZ
                        else: I = _r14.start + len(_r14)*_r14.step
                    else:
                        WR_[oWR+NA] = X + P
                        WR_[oWR+EN] = X + P
                        WI_[oWI+NA] = ZZ
                        WI_[oWI+EN] = -ZZ
                    EN = ENM2
                    _j = 60
                    break
                break
            if _j:
                _j = 0; continue
        break
    if NORM == 0.0:
        return
    for NN in range(1, N + 1):
        _p15 = 0
        while True:
            if _p15 == 0:
                EN = N + 1 - NN
                P = WR_[oWR+EN]
                Q = WI_[oWI+EN]
                NA = EN - 1
                _t16 = Q
                if _t16 < 0:
                    _p15 = 710
                    continue
                if _t16 == 0:
                    _p15 = 600
                    continue
                _j = 800
                break
            if _p15 == 600:
                M = EN
                H_[oH+EN+EN*s1H] = 1.0
                if NA == 0:
                    _j = 800
                    break
                for II in range(1, NA + 1):
                    I = EN - II
                    W = H_[oH+I+I*s1H] - P
                    R = H_[oH+I+EN*s1H]
                    if not M > NA:
                        _r17 = range(M, NA + 1)
                        for J in _r17:
                            R = R + H_[oH+I+J*s1H]*H_[oH+J+EN*s1H]
                        else: J = _r17.start + len(_r17)*_r17.step
                    if not WI_[oWI+I] >= 0.0:
                        ZZ = W
                        S = R
                    else:
                        M = I
                        if WI_[oWI+I] == 0.0:
                            T = W
                            if T == 0.0:
                                T = NORM
                                while True:
                                    T = 0.5*T
                                    if NORM + T > NORM:
                                        continue
                                    break
                                T = 2.0*T
                            H_[oH+I+EN*s1H] = -(R/T)
                            continue
                        X = H_[oH+I+(I + 1)*s1H]
                        Y = H_[oH+I+I*s1H+1]
                        Q = (WR_[oWR+I] - P)*(WR_[oWR+I] - P) + WI_[oWI+I]*WI_[oWI+I]
                        T = (X*S - ZZ*R)/Q
                        H_[oH+I+EN*s1H] = T
                        if not abs(X) <= abs(ZZ):
                            H_[oH+I+EN*s1H+1] = (-R - W*T)/X
                            continue
                        H_[oH+I+EN*s1H+1] = (-S - Y*T)/ZZ
                _j = 800
                break
            if _p15 == 710:
                M = NA
                if not abs(H_[oH+EN+NA*s1H]) <= abs(H_[oH+NA+EN*s1H]):
                    H_[oH+NA+NA*s1H] = Q/H_[oH+EN+NA*s1H]
                    H_[oH+NA+EN*s1H] = -((H_[oH+EN+EN*s1H] - P)/H_[oH+EN+NA*s1H])
                else:
                    cdiv(([0.0], 0), ([-H_[oH+NA+EN*s1H]], 0), ([H_[oH+NA+NA*s1H] - P], 0), ([Q], 0), (H_, oH+NA+NA*s1H), (H_, oH+NA+EN*s1H))
                H_[oH+EN+NA*s1H] = 0.0
                H_[oH+EN+EN*s1H] = 1.0
                ENM2 = NA - 1
                if ENM2 != 0:
                    for II in range(1, ENM2 + 1):
                        I = NA - II
                        W = H_[oH+I+I*s1H] - P
                        RA = 0.0
                        SA = H_[oH+I+EN*s1H]
                        _r18 = range(M, NA + 1)
                        for J in _r18:
                            RA = RA + H_[oH+I+J*s1H]*H_[oH+J+NA*s1H]
                            SA = SA + H_[oH+I+J*s1H]*H_[oH+J+EN*s1H]
                        else: J = _r18.start + len(_r18)*_r18.step
                        if not WI_[oWI+I] >= 0.0:
                            ZZ = W
                            R = RA
                            S = SA
                        else:
                            M = I
                            if WI_[oWI+I] == 0.0:
                                cdiv(([-RA], 0), ([-SA], 0), ([W], 0), ([Q], 0), (H_, oH+I+NA*s1H), (H_, oH+I+EN*s1H))
                                continue
                            X = H_[oH+I+(I + 1)*s1H]
                            Y = H_[oH+I+I*s1H+1]
                            VR = (WR_[oWR+I] - P)*(WR_[oWR+I] - P) + WI_[oWI+I]*WI_[oWI+I] - Q*Q
                            VI = (WR_[oWR+I] - P)*2.0*Q
                            if not (VR != 0.0 or VI != 0.0):
                                S1 = NORM*(abs(W) + abs(Q) + abs(X) + abs(Y) + abs(ZZ))
                                VR = S1
                                while True:
                                    VR = 0.5*VR
                                    if S1 + VR > S1:
                                        continue
                                    break
                                VR = 2.0*VR
                            cdiv(([X*R - ZZ*RA + Q*SA], 0), ([X*S - ZZ*SA - Q*RA], 0), ([VR], 0), ([VI], 0), (H_, oH+I+NA*s1H), (H_, oH+I+EN*s1H))
                            if not abs(X) <= abs(ZZ) + abs(Q):
                                H_[oH+I+NA*s1H+1] = (-RA - W*H_[oH+I+NA*s1H] + Q*H_[oH+I+EN*s1H])/X
                                H_[oH+I+EN*s1H+1] = (-SA - W*H_[oH+I+EN*s1H] - Q*H_[oH+I+NA*s1H])/X
                                continue
                            cdiv(([-R - Y*H_[oH+I+NA*s1H]], 0), ([-S - Y*H_[oH+I+EN*s1H]], 0), ([ZZ], 0), ([Q], 0), (H_, oH+I+NA*s1H+1), (H_, oH+I+EN*s1H+1))
            break
        if _j:
            _j = 0; continue
    _r19 = range(1, N + 1)
    for I in _r19:
        if not (I >= LOW and I <= IGH):
            _r20 = range(I, N + 1)
            for J in _r20:
                Z_[oZ+I+J*s1Z] = H_[oH+I+J*s1H]
            else: J = _r20.start + len(_r20)*_r20.step
    else: I = _r19.start + len(_r19)*_r19.step
    for JJ in range(LOW, N + 1):
        J = N + LOW - JJ
        M = min(J, IGH)
        _r21 = range(LOW, IGH + 1)
        for I in _r21:
            ZZ = 0.0
            _r22 = range(LOW, M + 1)
            for K in _r22:
                ZZ = ZZ + Z_[oZ+I+K*s1Z]*H_[oH+K+J*s1H]
            else: K = _r22.start + len(_r22)*_r22.step
            Z_[oZ+I+J*s1Z] = ZZ
        else: I = _r21.start + len(_r21)*_r21.step
    return
