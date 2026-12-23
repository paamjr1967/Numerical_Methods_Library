def cbal(_NM, _N, _AR, _AI, _LOW, _IGH, _SCALE):
    """Balance a complex general matrix and isolate eigenvalues whenever possible."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW_, oLOW = _LOW
    IGH_, oIGH = _IGH
    I = J = K = L = M = JJ = IEXC = 0
    C = F = G = R = S = B2 = RADIX = 0.0
    NOCONV = False
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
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
                    F = AR_[oAR+I+J*s1AR]
                    AR_[oAR+I+J*s1AR] = AR_[oAR+I+M*s1AR]
                    AR_[oAR+I+M*s1AR] = F
                    F = AI_[oAI+I+J*s1AI]
                    AI_[oAI+I+J*s1AI] = AI_[oAI+I+M*s1AI]
                    AI_[oAI+I+M*s1AI] = F
                for I in range(K, N + 1):
                    F = AR_[oAR+J+I*s1AR]
                    AR_[oAR+J+I*s1AR] = AR_[oAR+M+I*s1AR]
                    AR_[oAR+M+I*s1AR] = F
                    F = AI_[oAI+J+I*s1AI]
                    AI_[oAI+J+I*s1AI] = AI_[oAI+M+I*s1AI]
                    AI_[oAI+M+I*s1AI] = F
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
                        if AR_[oAR+J+I*s1AR] != 0.0 or AI_[oAI+J+I*s1AI] != 0.0:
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
                        if AR_[oAR+I+J*s1AR] != 0.0 or AI_[oAI+I+J*s1AI] != 0.0:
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
                            C = C + abs(AR_[oAR+J+I*s1AR]) + abs(AI_[oAI+J+I*s1AI])
                            R = R + abs(AR_[oAR+I+J*s1AR]) + abs(AI_[oAI+I+J*s1AI])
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
                            AR_[oAR+I+J*s1AR] = AR_[oAR+I+J*s1AR]*G
                            AI_[oAI+I+J*s1AI] = AI_[oAI+I+J*s1AI]*G
                        else: J = _r5.start + len(_r5)*_r5.step
                        _r6 = range(1, L + 1)
                        for J in _r6:
                            AR_[oAR+J+I*s1AR] = AR_[oAR+J+I*s1AR]*F
                            AI_[oAI+J+I*s1AI] = AI_[oAI+J+I*s1AI]*F
                        else: J = _r6.start + len(_r6)*_r6.step
                if NOCONV:
                    continue
                break
            LOW_[oLOW] = K
            IGH_[oIGH] = L
            return
        break
