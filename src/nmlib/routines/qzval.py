from .._rt import _sign, sqrt

def qzval(_NM, _N, _A, _B, _ALFR, _ALFI, _BETA, _MATZ, _Z):
    """The third step of the QZ algorithm for generalized eigenproblems.  Accepts a pair of real matrices, one in quasi-triangular form and the other in upper triangular form and computes the eigenvalues of the associated eigenproblem.  Usually preceded by QZHES, QZIT, and followed by QZVEC."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    I = J = EN = NA = NN = ISW = 0
    C = D = E = R = S = T = AN = A1 = A2 = BN = CQ = CZ = 0.0
    DI = DR = EI = TI = TR = U1 = U2 = V1 = V2 = A1I = A11 = A12 = 0.0
    A2I = A21 = A22 = B11 = B12 = B22 = SQI = SQR = SSI = SSR = SZI = SZR = 0.0
    A11I = A11R = A12I = A12R = A22I = A22R = EPSB = 0.0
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
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            if EN != 1:
                                if A_[oA+EN+NA*s1A] != 0.0:
                                    _p2 = 420
                                    continue
                            ALFR_[oALFR+EN] = A_[oA+EN+EN*s1A]
                            if B_[oB+EN+EN*s1B] < 0.0:
                                ALFR_[oALFR+EN] = -ALFR_[oALFR+EN]
                            BETA_[oBETA+EN] = abs(B_[oB+EN+EN*s1B])
                            ALFI_[oALFI+EN] = 0.0
                            _j = 510
                            break
                        if _p2 == 420:
                            if not abs(B_[oB+NA+NA*s1B]) <= EPSB:
                                _p3 = 0
                                while True:
                                    if _p3 == 0:
                                        if not abs(B_[oB+EN+EN*s1B]) > EPSB:
                                            A1 = A_[oA+EN+EN*s1A]
                                            A2 = A_[oA+EN+NA*s1A]
                                            BN = 0.0
                                        else:
                                            AN = abs(A_[oA+NA+NA*s1A]) + abs(A_[oA+NA+EN*s1A]) + abs(A_[oA+EN+NA*s1A]) + abs(A_[oA+EN+EN*s1A])
                                            BN = abs(B_[oB+NA+NA*s1B]) + abs(B_[oB+NA+EN*s1B]) + abs(B_[oB+EN+EN*s1B])
                                            A11 = A_[oA+NA+NA*s1A]/AN
                                            A12 = A_[oA+NA+EN*s1A]/AN
                                            A21 = A_[oA+EN+NA*s1A]/AN
                                            A22 = A_[oA+EN+EN*s1A]/AN
                                            B11 = B_[oB+NA+NA*s1B]/BN
                                            B12 = B_[oB+NA+EN*s1B]/BN
                                            B22 = B_[oB+EN+EN*s1B]/BN
                                            E = A11/B11
                                            EI = A22/B22
                                            S = A21/(B11*B22)
                                            T = (A22 - E*B22)/B22
                                            if not abs(E) <= abs(EI):
                                                E = EI
                                                T = (A11 - E*B11)/B11
                                            C = 0.5*(T - S*B12)
                                            D = C*C + S*(A12 - E*B12)
                                            if D < 0.0:
                                                _p2 = 480
                                                _j = 480
                                                break
                                            E = E + (C + _sign(sqrt(D), C))
                                            A11 = A11 - E*B11
                                            A12 = A12 - E*B12
                                            A22 = A22 - E*B22
                                            if not abs(A11) + abs(A12) < abs(A21) + abs(A22):
                                                A1 = A12
                                                A2 = A11
                                                _p3 = 435
                                                continue
                                            A1 = A22
                                            A2 = A21
                                        _p3 = 435
                                    if _p3 == 435:
                                        S = abs(A1) + abs(A2)
                                        U1 = A1/S
                                        U2 = A2/S
                                        R = _sign(sqrt(U1*U1 + U2*U2), U1)
                                        V1 = -((U1 + R)/R)
                                        V2 = -(U2/R)
                                        U2 = V2/V1
                                        _r4 = range(1, EN + 1)
                                        for I in _r4:
                                            T = A_[oA+I+EN*s1A] + U2*A_[oA+I+NA*s1A]
                                            A_[oA+I+EN*s1A] = A_[oA+I+EN*s1A] + T*V1
                                            A_[oA+I+NA*s1A] = A_[oA+I+NA*s1A] + T*V2
                                            T = B_[oB+I+EN*s1B] + U2*B_[oB+I+NA*s1B]
                                            B_[oB+I+EN*s1B] = B_[oB+I+EN*s1B] + T*V1
                                            B_[oB+I+NA*s1B] = B_[oB+I+NA*s1B] + T*V2
                                        else: I = _r4.start + len(_r4)*_r4.step
                                        if MATZ:
                                            _r5 = range(1, N + 1)
                                            for I in _r5:
                                                T = Z_[oZ+I+EN*s1Z] + U2*Z_[oZ+I+NA*s1Z]
                                                Z_[oZ+I+EN*s1Z] = Z_[oZ+I+EN*s1Z] + T*V1
                                                Z_[oZ+I+NA*s1Z] = Z_[oZ+I+NA*s1Z] + T*V2
                                            else: I = _r5.start + len(_r5)*_r5.step
                                        if BN == 0.0:
                                            _p2 = 475
                                            _j = 475
                                            break
                                        if AN < abs(E)*BN:
                                            _p2 = 455
                                            _j = 455
                                            break
                                        A1 = B_[oB+NA+NA*s1B]
                                        A2 = B_[oB+EN+NA*s1B]
                                        _p2 = 460
                                        _j = 460
                                        break
                                    break
                                if _j:
                                    _j = 0; continue
                            _p2 = 455
                        if _p2 == 455:
                            A1 = A_[oA+NA+NA*s1A]
                            A2 = A_[oA+EN+NA*s1A]
                            _p2 = 460
                        if _p2 == 460:
                            S = abs(A1) + abs(A2)
                            if S != 0.0:
                                U1 = A1/S
                                U2 = A2/S
                                R = _sign(sqrt(U1*U1 + U2*U2), U1)
                                V1 = -((U1 + R)/R)
                                V2 = -(U2/R)
                                U2 = V2/V1
                                _r6 = range(NA, N + 1)
                                for J in _r6:
                                    T = A_[oA+NA+J*s1A] + U2*A_[oA+EN+J*s1A]
                                    A_[oA+NA+J*s1A] = A_[oA+NA+J*s1A] + T*V1
                                    A_[oA+EN+J*s1A] = A_[oA+EN+J*s1A] + T*V2
                                    T = B_[oB+NA+J*s1B] + U2*B_[oB+EN+J*s1B]
                                    B_[oB+NA+J*s1B] = B_[oB+NA+J*s1B] + T*V1
                                    B_[oB+EN+J*s1B] = B_[oB+EN+J*s1B] + T*V2
                                else: J = _r6.start + len(_r6)*_r6.step
                            _p2 = 475
                        if _p2 == 475:
                            A_[oA+EN+NA*s1A] = 0.0
                            B_[oB+EN+NA*s1B] = 0.0
                            ALFR_[oALFR+NA] = A_[oA+NA+NA*s1A]
                            ALFR_[oALFR+EN] = A_[oA+EN+EN*s1A]
                            if B_[oB+NA+NA*s1B] < 0.0:
                                ALFR_[oALFR+NA] = -ALFR_[oALFR+NA]
                            if B_[oB+EN+EN*s1B] < 0.0:
                                ALFR_[oALFR+EN] = -ALFR_[oALFR+EN]
                            BETA_[oBETA+NA] = abs(B_[oB+NA+NA*s1B])
                            BETA_[oBETA+EN] = abs(B_[oB+EN+EN*s1B])
                            ALFI_[oALFI+EN] = 0.0
                            ALFI_[oALFI+NA] = 0.0
                            _p1 = 505
                            _j = 505
                            break
                        if _p2 == 480:
                            E = E + C
                            EI = sqrt(-D)
                            A11R = A11 - E*B11
                            A11I = EI*B11
                            A12R = A12 - E*B12
                            A12I = EI*B12
                            A22R = A22 - E*B22
                            A22I = EI*B22
                            if not abs(A11R) + abs(A11I) + abs(A12R) + abs(A12I) < abs(A21) + abs(A22R) + abs(A22I):
                                A1 = A12R
                                A1I = A12I
                                A2 = -A11R
                                A2I = -A11I
                            else:
                                A1 = A22R
                                A1I = A22I
                                A2 = -A21
                                A2I = 0.0
                            CZ = sqrt(A1*A1 + A1I*A1I)
                            if CZ != 0.0:
                                SZR = (A1*A2 + A1I*A2I)/CZ
                                SZI = (A1*A2I - A1I*A2)/CZ
                                R = sqrt(CZ*CZ + SZR*SZR + SZI*SZI)
                                CZ = CZ/R
                                SZR = SZR/R
                                SZI = SZI/R
                            else:
                                SZR = 1.0
                                SZI = 0.0
                            if not AN < (abs(E) + EI)*BN:
                                A1 = CZ*B11 + SZR*B12
                                A1I = SZI*B12
                                A2 = SZR*B22
                                A2I = SZI*B22
                            else:
                                A1 = CZ*A11 + SZR*A12
                                A1I = SZI*A12
                                A2 = CZ*A21 + SZR*A22
                                A2I = SZI*A22
                            CQ = sqrt(A1*A1 + A1I*A1I)
                            if CQ != 0.0:
                                SQR = (A1*A2 + A1I*A2I)/CQ
                                SQI = (A1*A2I - A1I*A2)/CQ
                                R = sqrt(CQ*CQ + SQR*SQR + SQI*SQI)
                                CQ = CQ/R
                                SQR = SQR/R
                                SQI = SQI/R
                            else:
                                SQR = 1.0
                                SQI = 0.0
                            SSR = SQR*SZR + SQI*SZI
                            SSI = SQR*SZI - SQI*SZR
                            I = 1
                            TR = CQ*CZ*A11 + CQ*SZR*A12 + SQR*CZ*A21 + SSR*A22
                            TI = CQ*SZI*A12 - SQI*CZ*A21 + SSI*A22
                            DR = CQ*CZ*B11 + CQ*SZR*B12 + SSR*B22
                            DI = CQ*SZI*B12 + SSI*B22
                            _p2 = 503
                            continue
                        if _p2 == 502:
                            I = 2
                            TR = SSR*A11 - SQR*CZ*A12 - CQ*SZR*A21 + CQ*CZ*A22
                            TI = -(SSI*A11) - SQI*CZ*A12 + CQ*SZI*A21
                            DR = SSR*B11 - SQR*CZ*B12 + CQ*CZ*B22
                            DI = -(SSI*B11) - SQI*CZ*B12
                            _p2 = 503
                        if _p2 == 503:
                            T = TI*DR - TR*DI
                            J = NA
                            if T < 0.0:
                                J = EN
                            R = sqrt(DR*DR + DI*DI)
                            BETA_[oBETA+J] = BN*R
                            ALFR_[oALFR+J] = AN*(TR*DR + TI*DI)/R
                            ALFI_[oALFI+J] = AN*T/R
                            if I == 1:
                                _p2 = 502
                                continue
                        break
                    if _j in (505,):
                        _j = 0; continue
                    if _j: break
                _p1 = 505
            if _p1 == 505:
                ISW = 3 - ISW
            break
        if _j:
            _j = 0; continue
    return
