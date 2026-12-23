def balanc(_NM, _N, _A, _LOW, _IGH, _SCALE):
    """Balance a real general matrix and isolate eigenvalues whenever possible."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW_, oLOW = _LOW
    IGH_, oIGH = _IGH
    I = J = K = L = M = JJ = IEXC = 0
    C = F = G = R = S = B2 = RADIX = 0.0
    NOCONV = False
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    SCALE_, oSCALE_ = _SCALE
    oSCALE = oSCALE_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            RADIX = 16.0
            B2 = RADIX*RADIX
            K = 1
            L = N
            _p1 = 100
            continue
        if _p1 == 20:
            SCALE_[oSCALE+M] = float(J)
            if J != M:
                for I in range(1, L + 1):
                    F = A_[oA+I+J*s1A]
                    A_[oA+I+J*s1A] = A_[oA+I+M*s1A]
                    A_[oA+I+M*s1A] = F
                for I in range(K, N + 1):
                    F = A_[oA+J+I*s1A]
                    A_[oA+J+I*s1A] = A_[oA+M+I*s1A]
                    A_[oA+M+I*s1A] = F
            _t2 = IEXC
            if _t2 == 1:
                _p1 = 80
                continue
            if _t2 == 2:
                _p1 = 130
                continue
            _p1 = 80
        if _p1 == 80:
            if L == 1:
                LOW_[oLOW] = K
                IGH_[oIGH] = L
                return
            L = L - 1
            _p1 = 100
        if _p1 == 100:
            for JJ in range(1, L + 1):
                J = L + 1 - JJ
                for I in range(1, L + 1):
                    if I != J:
                        if A_[oA+J+I*s1A] != 0.0:
                            _j = 120
                            break
                if _j:
                    _j = 0; continue
                M = L
                IEXC = 1
                _p1 = 20
                _j = 20
                break
            if _j:
                _j = 0; continue
            _p1 = 140
            continue
        if _p1 == 130:
            K = K + 1
            _p1 = 140
        if _p1 == 140:
            _r3 = range(K, L + 1)
            for J in _r3:
                for I in range(K, L + 1):
                    if I != J:
                        if A_[oA+I+J*s1A] != 0.0:
                            _j = 170
                            break
                if _j:
                    _j = 0; continue
                M = K
                IEXC = 2
                _p1 = 20
                _j = 20
                break
            else: J = _r3.start + len(_r3)*_r3.step
            if _j:
                _j = 0; continue
            for I in range(K, L + 1):
                SCALE_[oSCALE+I] = 1.0
            while True:
                NOCONV = False
                for I in range(K, L + 1):
                    C = 0.0
                    R = 0.0
                    _r4 = range(K, L + 1)
                    for J in _r4:
                        if J != I:
                            C = C + abs(A_[oA+J+I*s1A])
                            R = R + abs(A_[oA+I+J*s1A])
                    else: J = _r4.start + len(_r4)*_r4.step
                    if not (C == 0.0 or R == 0.0):
                        G = R/RADIX
                        F = 1.0
                        S = C + R
                        while True:
                            if not C >= G:
                                F = F*RADIX
                                C = C*B2
                                continue
                            break
                        G = R*RADIX
                        while True:
                            if not C < G:
                                F = F/RADIX
                                C = C/B2
                                continue
                            break
                        if (C + R)/F >= 0.95*S:
                            continue
                        G = 1.0/F
                        SCALE_[oSCALE+I] = SCALE_[oSCALE+I]*F
                        NOCONV = True
                        _r5 = range(K, N + 1)
                        for J in _r5:
                            A_[oA+I+J*s1A] = A_[oA+I+J*s1A]*G
                        else: J = _r5.start + len(_r5)*_r5.step
                        _r6 = range(1, L + 1)
                        for J in _r6:
                            A_[oA+J+I*s1A] = A_[oA+J+I*s1A]*F
                        else: J = _r6.start + len(_r6)*_r6.step
                if NOCONV:
                    continue
                break
            LOW_[oLOW] = K
            IGH_[oIGH] = L
            return
        break
