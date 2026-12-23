from .._rt import sqrt

def qzvec(_NM, _N, _A, _B, _ALFR, _ALFI, _BETA, _Z):
    """The optional fourth step of the QZ algorithm for generalized eigenproblems.  Accepts a matrix in quasi-triangular form and another in upper triangular and computes the eigenvectors of the triangular problem and transforms them back to the original coordinates Usually preceded by QZHES, QZIT, and QZVAL."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    I = J = K = M = EN = II = JJ = NA = NN = ISW = ENM2 = 0
    D = Q = R = S = T = W = X = Y = DI = DR = RA = RR = 0.0
    SA = TI = TR = T1 = T2 = W1 = X1 = ZZ = Z1 = ALFM = ALMI = ALMR = 0.0
    BETM = EPSB = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    ALFR_, oALFR_ = _ALFR
    oALFR = oALFR_ - 1
    ALFI_, oALFI_ = _ALFI
    oALFI = oALFI_ - 1
    BETA_, oBETA_ = _BETA
    oBETA = oBETA_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _j = 0
    EPSB = B_[oB+N+s1B]
    ISW = 1
    for NN in range(1, N + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                EN = N + 1 - NN
                NA = EN - 1
                if ISW != 2:
                    if ALFI_[oALFI+EN] == 0.0:
                        M = EN
                        B_[oB+EN+EN*s1B] = 1.0
                        if NA == 0:
                            _j = 800
                            break
                        ALFM = ALFR_[oALFR+M]
                        BETM = BETA_[oBETA+M]
                        for II in range(1, NA + 1):
                            _p2 = 0
                            while True:
                                if _p2 == 0:
                                    I = EN - II
                                    W = BETM*A_[oA+I+I*s1A] - ALFM*B_[oB+I+I*s1B]
                                    R = 0.0
                                    _r3 = range(M, EN + 1)
                                    for J in _r3:
                                        R = R + (BETM*A_[oA+I+J*s1A] - ALFM*B_[oB+I+J*s1B])*B_[oB+J+EN*s1B]
                                    else: J = _r3.start + len(_r3)*_r3.step
                                    if not (I == 1 or ISW == 2):
                                        if BETM*A_[oA+I+(I - 1)*s1A] == 0.0:
                                            _p2 = 630
                                            continue
                                        ZZ = W
                                        S = R
                                        _p2 = 690
                                        continue
                                    _p2 = 630
                                if _p2 == 630:
                                    M = I
                                    if ISW != 2:
                                        T = W
                                        if W == 0.0:
                                            T = EPSB
                                        B_[oB+I+EN*s1B] = -(R/T)
                                        _j = 700
                                        break
                                    X = BETM*A_[oA+I+(I + 1)*s1A] - ALFM*B_[oB+I+(I + 1)*s1B]
                                    Y = BETM*A_[oA+I+I*s1A+1]
                                    Q = W*ZZ - X*Y
                                    T = (X*S - ZZ*R)/Q
                                    B_[oB+I+EN*s1B] = T
                                    if not abs(X) <= abs(ZZ):
                                        B_[oB+I+EN*s1B+1] = (-R - W*T)/X
                                    else:
                                        B_[oB+I+EN*s1B+1] = (-S - Y*T)/ZZ
                                    _p2 = 690
                                if _p2 == 690:
                                    ISW = 3 - ISW
                                break
                            if _j:
                                _j = 0; continue
                        _j = 800
                        break
                    M = NA
                    ALMR = ALFR_[oALFR+M]
                    ALMI = ALFI_[oALFI+M]
                    BETM = BETA_[oBETA+M]
                    Y = BETM*A_[oA+EN+NA*s1A]
                    B_[oB+NA+NA*s1B] = -(ALMI*B_[oB+EN+EN*s1B]/Y)
                    B_[oB+NA+EN*s1B] = (ALMR*B_[oB+EN+EN*s1B] - BETM*A_[oA+EN+EN*s1A])/Y
                    B_[oB+EN+NA*s1B] = 0.0
                    B_[oB+EN+EN*s1B] = 1.0
                    ENM2 = NA - 1
                    if ENM2 == 0:
                        _p1 = 795
                        continue
                    for II in range(1, ENM2 + 1):
                        _p4 = 0
                        while True:
                            if _p4 == 0:
                                I = NA - II
                                W = BETM*A_[oA+I+I*s1A] - ALMR*B_[oB+I+I*s1B]
                                W1 = -(ALMI*B_[oB+I+I*s1B])
                                RA = 0.0
                                SA = 0.0
                                _r5 = range(M, EN + 1)
                                for J in _r5:
                                    X = BETM*A_[oA+I+J*s1A] - ALMR*B_[oB+I+J*s1B]
                                    X1 = -(ALMI*B_[oB+I+J*s1B])
                                    RA = RA + X*B_[oB+J+NA*s1B] - X1*B_[oB+J+EN*s1B]
                                    SA = SA + X*B_[oB+J+EN*s1B] + X1*B_[oB+J+NA*s1B]
                                else: J = _r5.start + len(_r5)*_r5.step
                                if not (I == 1 or ISW == 2):
                                    if BETM*A_[oA+I+(I - 1)*s1A] == 0.0:
                                        _p4 = 770
                                        continue
                                    ZZ = W
                                    Z1 = W1
                                    R = RA
                                    S = SA
                                    ISW = 2
                                    _j = 790
                                    break
                                _p4 = 770
                            if _p4 == 770:
                                M = I
                                if ISW == 2:
                                    _p4 = 780
                                    continue
                                TR = -RA
                                TI = -SA
                                _p4 = 773
                            if _p4 == 773:
                                DR = W
                                DI = W1
                                _p4 = 775
                            if _p4 == 775:
                                if not abs(DI) > abs(DR):
                                    RR = DI/DR
                                    D = DR + DI*RR
                                    T1 = (TR + TI*RR)/D
                                    T2 = (TI - TR*RR)/D
                                    _t6 = ISW
                                    if _t6 == 1:
                                        _p4 = 787
                                        continue
                                    if _t6 == 2:
                                        _p4 = 782
                                        continue
                                RR = DR/DI
                                D = DR*RR + DI
                                T1 = (TR*RR + TI)/D
                                T2 = (TI*RR - TR)/D
                                _t7 = ISW
                                if _t7 == 1:
                                    _p4 = 787
                                    continue
                                if _t7 == 2:
                                    _p4 = 782
                                    continue
                                _p4 = 780
                            if _p4 == 780:
                                X = BETM*A_[oA+I+(I + 1)*s1A] - ALMR*B_[oB+I+(I + 1)*s1B]
                                X1 = -(ALMI*B_[oB+I+(I + 1)*s1B])
                                Y = BETM*A_[oA+I+I*s1A+1]
                                TR = Y*RA - W*R + W1*S
                                TI = Y*SA - W*S - W1*R
                                DR = W*ZZ - W1*Z1 - X*Y
                                DI = W*Z1 + W1*ZZ - X1*Y
                                if DR == 0.0 and DI == 0.0:
                                    DR = EPSB
                                _p4 = 775
                                continue
                            if _p4 == 782:
                                B_[oB+I+NA*s1B+1] = T1
                                B_[oB+I+EN*s1B+1] = T2
                                ISW = 1
                                if not abs(Y) > abs(W) + abs(W1):
                                    TR = -RA - X*B_[oB+I+NA*s1B+1] + X1*B_[oB+I+EN*s1B+1]
                                    TI = -SA - X*B_[oB+I+EN*s1B+1] - X1*B_[oB+I+NA*s1B+1]
                                    _p4 = 773
                                    continue
                                T1 = (-R - ZZ*B_[oB+I+NA*s1B+1] + Z1*B_[oB+I+EN*s1B+1])/Y
                                T2 = (-S - ZZ*B_[oB+I+EN*s1B+1] - Z1*B_[oB+I+NA*s1B+1])/Y
                                _p4 = 787
                            if _p4 == 787:
                                B_[oB+I+NA*s1B] = T1
                                B_[oB+I+EN*s1B] = T2
                            break
                        if _j:
                            _j = 0; continue
                _p1 = 795
            if _p1 == 795:
                ISW = 3 - ISW
            break
        if _j:
            _j = 0; continue
    for JJ in range(1, N + 1):
        J = N + 1 - JJ
        _r8 = range(1, N + 1)
        for I in _r8:
            ZZ = 0.0
            for K in range(1, J + 1):
                ZZ = ZZ + Z_[oZ+I+K*s1Z]*B_[oB+K+J*s1B]
            Z_[oZ+I+J*s1Z] = ZZ
        else: I = _r8.start + len(_r8)*_r8.step
    _r9 = range(1, N + 1)
    for J in _r9:
        _p10 = 0
        while True:
            if _p10 == 0:
                D = 0.0
                if ISW != 2:
                    if ALFI_[oALFI+J] != 0.0:
                        _p10 = 945
                        continue
                    _r11 = range(1, N + 1)
                    for I in _r11:
                        if abs(Z_[oZ+I+J*s1Z]) > D:
                            D = abs(Z_[oZ+I+J*s1Z])
                    else: I = _r11.start + len(_r11)*_r11.step
                    _r12 = range(1, N + 1)
                    for I in _r12:
                        Z_[oZ+I+J*s1Z] = Z_[oZ+I+J*s1Z]/D
                    else: I = _r12.start + len(_r12)*_r12.step
                    _j = 950
                    break
                _r13 = range(1, N + 1)
                for I in _r13:
                    R = abs(Z_[oZ+I+(J - 1)*s1Z]) + abs(Z_[oZ+I+J*s1Z])
                    if R != 0.0:
                        R = R*sqrt((Z_[oZ+I+(J - 1)*s1Z]/R)**2 + (Z_[oZ+I+J*s1Z]/R)**2)
                    if R > D:
                        D = R
                else: I = _r13.start + len(_r13)*_r13.step
                _r14 = range(1, N + 1)
                for I in _r14:
                    Z_[oZ+I+(J - 1)*s1Z] = Z_[oZ+I+(J - 1)*s1Z]/D
                    Z_[oZ+I+J*s1Z] = Z_[oZ+I+J*s1Z]/D
                else: I = _r14.start + len(_r14)*_r14.step
                _p10 = 945
            if _p10 == 945:
                ISW = 3 - ISW
            break
        if _j:
            _j = 0; continue
    else: J = _r9.start + len(_r9)*_r9.step
    return
