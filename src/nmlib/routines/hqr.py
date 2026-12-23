from .._rt import _sign, sqrt

def hqr(_NM, _N, _LOW, _IGH, _H, _WR, _WI, _IERR):
    """Compute the eigenvalues of a real upper Hessenberg matrix using the QR method."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    IERR_, oIERR = _IERR
    I = J = K = L = M = EN = LL = MM = NA = ITN = ITS = MP2 = 0
    ENM2 = 0
    P = Q = R = S = T = W = X = Y = ZZ = NORM = S1 = S2 = 0.0
    NOTLAS = False
    H_, oH_ = _H
    s1H = NM
    oH = oH_ - s1H - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    WI_, oWI_ = _WI
    oWI = oWI_ - 1
    _j = 0
    IERR_[oIERR] = 0
    NORM = 0.0
    K = 1
    for I in range(1, N + 1):
        _r1 = range(K, N + 1)
        for J in _r1:
            NORM = NORM + abs(H_[oH+I+J*s1H])
        else: J = _r1.start + len(_r1)*_r1.step
        K = I
        if not (I >= LOW and I <= IGH):
            WR_[oWR+I] = H_[oH+I+I*s1H]
            WI_[oWI+I] = 0.0
    EN = IGH
    T = 0.0
    ITN = 30*N
    while True:
        _p2 = 0
        while True:
            if _p2 == 0:
                if EN < LOW:
                    return
                ITS = 0
                NA = EN - 1
                ENM2 = NA - 1
                while True:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            for LL in range(LOW, EN + 1):
                                L = EN + LOW - LL
                                if L == LOW:
                                    _p3 = 100
                                    _j = 100
                                    break
                                S = abs(H_[oH+L+(L - 1)*s1H-1]) + abs(H_[oH+L+L*s1H])
                                if S == 0.0:
                                    S = NORM
                                S2 = S + abs(H_[oH+L+(L - 1)*s1H])
                                if S2 == S:
                                    _p3 = 100
                                    _j = 100
                                    break
                            if _j:
                                _j = 0; continue
                            _p3 = 100
                        if _p3 == 100:
                            X = H_[oH+EN+EN*s1H]
                            if L != EN:
                                _p4 = 0
                                while True:
                                    if _p4 == 0:
                                        Y = H_[oH+NA+NA*s1H]
                                        W = H_[oH+EN+NA*s1H]*H_[oH+NA+EN*s1H]
                                        if L == NA:
                                            _p2 = 280
                                            _j = 280
                                            break
                                        if ITN == 0:
                                            IERR_[oIERR] = EN
                                            return
                                        if not (ITS != 10 and ITS != 20):
                                            T = T + X
                                            for I in range(LOW, EN + 1):
                                                H_[oH+I+I*s1H] = H_[oH+I+I*s1H] - X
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
                                                _p4 = 150
                                                _j = 150
                                                break
                                            S1 = abs(P)*(abs(H_[oH+M+(M - 1)*s1H-1]) + abs(ZZ) + abs(H_[oH+M+(M + 1)*s1H+1]))
                                            S2 = S1 + abs(H_[oH+M+(M - 1)*s1H])*(abs(Q) + abs(R))
                                            if S2 == S1:
                                                _p4 = 150
                                                _j = 150
                                                break
                                        if _j:
                                            _j = 0; continue
                                        _p4 = 150
                                    if _p4 == 150:
                                        MP2 = M + 2
                                        for I in range(MP2, EN + 1):
                                            H_[oH+I+(I - 2)*s1H] = 0.0
                                            if I != MP2:
                                                H_[oH+I+(I - 3)*s1H] = 0.0
                                        _r5 = range(M, NA + 1)
                                        for K in _r5:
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
                                            _r6 = range(K, EN + 1)
                                            for J in _r6:
                                                P = H_[oH+K+J*s1H] + Q*H_[oH+K+J*s1H+1]
                                                if NOTLAS:
                                                    P = P + R*H_[oH+K+J*s1H+2]
                                                    H_[oH+K+J*s1H+2] = H_[oH+K+J*s1H+2] - P*ZZ
                                                H_[oH+K+J*s1H+1] = H_[oH+K+J*s1H+1] - P*Y
                                                H_[oH+K+J*s1H] = H_[oH+K+J*s1H] - P*X
                                            else: J = _r6.start + len(_r6)*_r6.step
                                            J = min(EN, K + 3)
                                            for I in range(L, J + 1):
                                                P = X*H_[oH+I+K*s1H] + Y*H_[oH+I+(K + 1)*s1H]
                                                if NOTLAS:
                                                    P = P + ZZ*H_[oH+I+(K + 2)*s1H]
                                                    H_[oH+I+(K + 2)*s1H] = H_[oH+I+(K + 2)*s1H] - P*R
                                                H_[oH+I+(K + 1)*s1H] = H_[oH+I+(K + 1)*s1H] - P*Q
                                                H_[oH+I+K*s1H] = H_[oH+I+K*s1H] - P
                                        else: K = _r5.start + len(_r5)*_r5.step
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
                WR_[oWR+EN] = X + T
                WI_[oWI+EN] = 0.0
                EN = NA
                _j = 60
                break
            if _p2 == 280:
                P = (Y - X)/2.0
                Q = P*P + W
                ZZ = sqrt(abs(Q))
                X = X + T
                if not Q < 0.0:
                    ZZ = P + _sign(ZZ, P)
                    WR_[oWR+NA] = X + ZZ
                    WR_[oWR+EN] = WR_[oWR+NA]
                    if ZZ != 0.0:
                        WR_[oWR+EN] = X - W/ZZ
                    WI_[oWI+NA] = 0.0
                    WI_[oWI+EN] = 0.0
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
