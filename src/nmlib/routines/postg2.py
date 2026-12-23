from .._rt import _drange, _idiv
from .cosgen import cosgen
from .s1merg import s1merg
from .tri3 import tri3
from .trix import trix

def postg2(_NPEROD, _N, _M, _A, _BB, _C, _IDIMQ, _Q, _B, _B2, _B3, _W, _W2, _W3, _D, _TCOS, _P):
    """Subsidiary to POISTG"""
    NPEROD = _NPEROD[0][_NPEROD[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    IDIMQ = _IDIMQ[0][_IDIMQ[1]]
    NP = MR = IP = IPSTOR = I2R = JR = NR = NLAST = KR = LR = NROD = JSTART = 0
    JSTOP = I2RBY2 = J = IJUMP = JP1 = JP2 = JP3 = JM1 = JM2 = JM3 = I = NRODPR = 0
    II = NLASTP = JSTEP = 0
    FNUM = FNUM2 = FI = T = 0.0
    EQ1 = [0, 0, 0, 0]
    A_, oA_ = _A
    oA = oA_ - 1
    BB_, oBB_ = _BB
    oBB = oBB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    Q_, oQ_ = _Q
    s1Q = IDIMQ
    oQ = oQ_ - s1Q - 1
    B_, oB_ = _B
    oB = oB_ - 1
    B2_, oB2_ = _B2
    oB2 = oB2_ - 1
    B3_, oB3_ = _B3
    oB3 = oB3_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    W2_, oW2_ = _W2
    oW2 = oW2_ - 1
    W3_, oW3_ = _W3
    oW3 = oW3_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    TCOS_, oTCOS_ = _TCOS
    oTCOS = oTCOS_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NP = NPEROD
            FNUM = 0.5*_idiv(NP, 3)
            FNUM2 = 0.5*_idiv(NP, 2)
            MR = M
            IP = -MR
            IPSTOR = 0
            I2R = 1
            JR = 2
            NR = N
            NLAST = N
            KR = 1
            LR = 0
            if not NR <= 3:
                while True:
                    JR = 2*I2R
                    NROD = 1
                    if _idiv(NR, 2)*2 == NR:
                        NROD = 0
                    JSTART = 1
                    JSTOP = NLAST - JR
                    if NROD == 0:
                        JSTOP = JSTOP - I2R
                    I2RBY2 = _idiv(I2R, 2)
                    if not JSTOP >= JSTART:
                        J = JR
                    else:
                        IJUMP = 1
                        _r2 = _drange(JSTART, JSTOP, JR)
                        for J in _r2:
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    JP1 = J + I2RBY2
                                    JP2 = J + I2R
                                    JP3 = JP2 + I2RBY2
                                    JM1 = J - I2RBY2
                                    JM2 = J - I2R
                                    JM3 = JM2 - I2RBY2
                                    if J == 1:
                                        cosgen(([I2R], 0), ([1], 0), ([FNUM], 0), ([0.5], 0), _TCOS)
                                        if I2R == 1:
                                            for I in range(1, MR + 1):
                                                B_[oB+I] = Q_[oQ+I+s1Q]
                                                Q_[oQ+I+s1Q] = Q_[oQ+I+2*s1Q]
                                            _p3 = 112
                                            continue
                                        for I in range(1, MR + 1):
                                            B_[oB+I] = Q_[oQ+I+s1Q] + 0.5*(Q_[oQ+I+JP2*s1Q] - Q_[oQ+I+JP1*s1Q] - Q_[oQ+I+JP3*s1Q])
                                            Q_[oQ+I+s1Q] = Q_[oQ+I+JP2*s1Q] + Q_[oQ+I+s1Q] - Q_[oQ+I+JP1*s1Q]
                                    else:
                                        _p4 = 0
                                        while True:
                                            if _p4 == 0:
                                                _t5 = IJUMP
                                                if _t5 == 1:
                                                    _p4 = 107
                                                    continue
                                                if _t5 == 2:
                                                    _p4 = 108
                                                    continue
                                                _p4 = 107
                                            if _p4 == 107:
                                                IJUMP = 2
                                                cosgen(([I2R], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                                                _p4 = 108
                                            if _p4 == 108:
                                                if I2R == 1:
                                                    for I in range(1, MR + 1):
                                                        B_[oB+I] = 2.0*Q_[oQ+I+J*s1Q]
                                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                                                    _p3 = 112
                                                    _j = 112
                                                    break
                                                for I in range(1, MR + 1):
                                                    FI = Q_[oQ+I+J*s1Q]
                                                    Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q] + Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                                                    B_[oB+I] = FI + Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM3*s1Q] - Q_[oQ+I+JP3*s1Q]
                                            break
                                        if _j:
                                            _j = 0; continue
                                    _p3 = 112
                                if _p3 == 112:
                                    trix(([I2R], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    for I in range(1, MR + 1):
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                                break
                        else: J = _r2.start + len(_r2)*_r2.step
                        J = JSTOP + JR
                    NLAST = J
                    JM1 = J - I2RBY2
                    JM2 = J - I2R
                    JM3 = JM2 - I2RBY2
                    if NROD != 0:
                        _p6 = 0
                        while True:
                            if _p6 == 0:
                                if I2R == 1:
                                    for I in range(1, MR + 1):
                                        B_[oB+I] = Q_[oQ+I+J*s1Q]
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q]
                                else:
                                    for I in range(1, MR + 1):
                                        B_[oB+I] = Q_[oQ+I+J*s1Q] + 0.5*(Q_[oQ+I+JM2*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JM3*s1Q])
                                    if NRODPR == 0:
                                        for I in range(1, MR + 1):
                                            II = IP + I
                                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + P_[oP+II]
                                        IP = IP - MR
                                    else:
                                        for I in range(1, MR + 1):
                                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] + Q_[oQ+I+JM2*s1Q]
                                    if LR == 0:
                                        _p6 = 123
                                        continue
                                    cosgen(([LR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+KR+1))
                                _p6 = 123
                            if _p6 == 123:
                                cosgen(([KR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), _TCOS)
                                trix(([KR], 0), ([LR], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                for I in range(1, MR + 1):
                                    Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                                KR = KR + I2R
                            break
                    else:
                        JP1 = J + I2RBY2
                        JP2 = J + I2R
                        if I2R == 1:
                            for I in range(1, MR + 1):
                                B_[oB+I] = Q_[oQ+I+J*s1Q]
                            TCOS_[oTCOS+1] = 0.0
                            trix(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                            IP = 0
                            IPSTOR = MR
                            for I in range(1, MR + 1):
                                P_[oP+I] = B_[oB+I]
                                B_[oB+I] = B_[oB+I] + Q_[oQ+I+N*s1Q]
                            TCOS_[oTCOS+1] = -1.0 + 2*_idiv(NP, 2)
                            TCOS_[oTCOS+2] = 0.0
                            trix(([1], 0), ([1], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                            for I in range(1, MR + 1):
                                Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + P_[oP+I] + B_[oB+I]
                        else:
                            for I in range(1, MR + 1):
                                B_[oB+I] = Q_[oQ+I+J*s1Q] + 0.5*(Q_[oQ+I+JM2*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JM3*s1Q])
                            if NRODPR == 0:
                                for I in range(1, MR + 1):
                                    II = IP + I
                                    B_[oB+I] = B_[oB+I] + P_[oP+II]
                            else:
                                for I in range(1, MR + 1):
                                    B_[oB+I] = B_[oB+I] + Q_[oQ+I+JP2*s1Q] - Q_[oQ+I+JP1*s1Q]
                            cosgen(([I2R], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                            trix(([I2R], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                            IP = IP + MR
                            IPSTOR = max(IPSTOR, IP + MR)
                            for I in range(1, MR + 1):
                                II = IP + I
                                P_[oP+II] = B_[oB+I] + 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                                B_[oB+I] = P_[oP+II] + Q_[oQ+I+JP2*s1Q]
                            if LR != 0:
                                cosgen(([LR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+I2R+1))
                                s1merg(_TCOS, ([0], 0), ([I2R], 0), ([I2R], 0), ([LR], 0), ([KR], 0))
                            else:
                                for I in range(1, I2R + 1):
                                    II = KR + I
                                    TCOS_[oTCOS+II] = TCOS_[oTCOS+I]
                            cosgen(([KR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), _TCOS)
                            trix(([KR], 0), ([KR], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                            for I in range(1, MR + 1):
                                II = IP + I
                                Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + P_[oP+II] + B_[oB+I]
                        LR = KR
                        KR = KR + JR
                    NR = _idiv(NLAST - 1, JR) + 1
                    if NR <= 3:
                        _p1 = 142
                        _j = 142
                        break
                    I2R = JR
                    NRODPR = NROD
                    continue
                if _j:
                    _j = 0; continue
            _p1 = 142
        if _p1 == 142:
            J = 1 + JR
            JM1 = J - I2R
            JP1 = J + I2R
            JM2 = NLAST - I2R
            if NR != 2:
                if LR == 0:
                    _p7 = 0
                    while True:
                        if _p7 == 0:
                            if N == 3:
                                _p8 = 0
                                while True:
                                    if _p8 == 0:
                                        _t9 = NP
                                        if _t9 == 1:
                                            _p8 = 143
                                            continue
                                        if _t9 == 2:
                                            _p8 = 148
                                            continue
                                        if _t9 == 3:
                                            _p8 = 143
                                            continue
                                        _p8 = 143
                                    if _p8 == 143:
                                        for I in range(1, MR + 1):
                                            B_[oB+I] = Q_[oQ+I+2*s1Q]
                                            B2_[oB2+I] = Q_[oQ+I+s1Q] + Q_[oQ+I+3*s1Q]
                                            B3_[oB3+I] = 0.0
                                        _t10 = NP
                                        if _t10 == 1:
                                            _p8 = 146
                                            continue
                                        if _t10 == 2:
                                            _p8 = 146
                                            continue
                                        if _t10 == 3:
                                            _p8 = 145
                                            continue
                                        _p8 = 145
                                    if _p8 == 145:
                                        TCOS_[oTCOS+1] = -1.0
                                        TCOS_[oTCOS+2] = 1.0
                                        EQ1[0] = 1
                                        _p8 = 147
                                        continue
                                    if _p8 == 146:
                                        TCOS_[oTCOS+1] = -2.0
                                        TCOS_[oTCOS+2] = 1.0
                                        TCOS_[oTCOS+3] = -1.0
                                        EQ1[0] = 2
                                        _p8 = 147
                                    if _p8 == 147:
                                        EQ1[1] = 1
                                        EQ1[2] = 0
                                        EQ1[3] = 0
                                        _p8 = 150
                                        continue
                                    if _p8 == 148:
                                        for I in range(1, MR + 1):
                                            B_[oB+I] = Q_[oQ+I+2*s1Q]
                                            B2_[oB2+I] = Q_[oQ+I+3*s1Q]
                                            B3_[oB3+I] = Q_[oQ+I+s1Q]
                                        cosgen(([3], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                                        TCOS_[oTCOS+4] = -1.0
                                        TCOS_[oTCOS+5] = 1.0
                                        TCOS_[oTCOS+6] = -1.0
                                        TCOS_[oTCOS+7] = 1.0
                                        EQ1[0] = 3
                                        EQ1[1] = 2
                                        EQ1[2] = 1
                                        EQ1[3] = 1
                                        _p8 = 150
                                    if _p8 == 150:
                                        tri3(([MR], 0), _A, _BB, _C, (EQ1, 0), _B, _B2, _B3, _TCOS, _D, _W, _W2, _W3)
                                        for I in range(1, MR + 1):
                                            B_[oB+I] = B_[oB+I] + B2_[oB2+I] + B3_[oB3+I]
                                        _t11 = NP
                                        if _t11 == 1:
                                            _p8 = 153
                                            continue
                                        if _t11 == 2:
                                            _p8 = 153
                                            continue
                                        if _t11 == 3:
                                            _p8 = 152
                                            continue
                                        _p8 = 152
                                    if _p8 == 152:
                                        TCOS_[oTCOS+1] = 2.0
                                        trix(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                        _p8 = 153
                                    if _p8 == 153:
                                        for I in range(1, MR + 1):
                                            Q_[oQ+I+2*s1Q] = B_[oB+I]
                                            B_[oB+I] = Q_[oQ+I+s1Q] + B_[oB+I]
                                        TCOS_[oTCOS+1] = -1.0 + 4.0*FNUM
                                        trix(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                        for I in range(1, MR + 1):
                                            Q_[oQ+I+s1Q] = B_[oB+I]
                                        JR = 1
                                        I2R = 0
                                        _p1 = 188
                                        _j = 188
                                        break
                                    break
                                if _j: break
                            for I in range(1, MR + 1):
                                B_[oB+I] = Q_[oQ+I+J*s1Q] + Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + Q_[oQ+I+NLAST*s1Q] - Q_[oQ+I+JM2*s1Q]
                            _t12 = NP
                            if _t12 == 1:
                                _p7 = 158
                                continue
                            if _t12 == 2:
                                _p7 = 160
                                continue
                            if _t12 == 3:
                                _p7 = 158
                                continue
                            _p7 = 158
                        if _p7 == 158:
                            for I in range(1, MR + 1):
                                B2_[oB2+I] = Q_[oQ+I+s1Q] + Q_[oQ+I+NLAST*s1Q] + Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q]
                                B3_[oB3+I] = 0.0
                            EQ1[0] = NLAST - 1
                            EQ1[1] = NLAST + JR - 1
                            cosgen(([JR - 1], 0), ([1], 0), ([0.0], 0), ([1.0], 0), (TCOS_, oTCOS+NLAST))
                            TCOS_[oTCOS+EQ1[1]] = float(2*NP - 4)
                            cosgen(([JR], 0), ([1], 0), ([0.5 - FNUM], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[1]+1))
                            EQ1[2] = _idiv(3 - NP, 2)
                            s1merg(_TCOS, (EQ1, 0), ([JR - EQ1[2]], 0), ([EQ1[1] - EQ1[2]], 0), ([JR + EQ1[2]], 0), ([0], 0))
                            EQ1[0] = EQ1[0] - 1 + EQ1[2]
                            cosgen(([JR], 0), ([1], 0), ([FNUM], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[0]+1))
                            EQ1[1] = JR
                            EQ1[2] = 0
                            EQ1[3] = 0
                            _p7 = 162
                            continue
                        if _p7 == 160:
                            for I in range(1, MR + 1):
                                FI = (Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])/2.0
                                B2_[oB2+I] = Q_[oQ+I+s1Q] + FI
                                B3_[oB3+I] = Q_[oQ+I+NLAST*s1Q] + FI
                            EQ1[0] = NLAST + JR - 1
                            EQ1[1] = EQ1[0] + JR - 1
                            cosgen(([JR - 1], 0), ([1], 0), ([0.0], 0), ([1.0], 0), (TCOS_, oTCOS+EQ1[0]+1))
                            cosgen(([NLAST], 0), ([1], 0), ([0.5], 0), ([0.0], 0), (TCOS_, oTCOS+EQ1[1]+1))
                            s1merg(_TCOS, (EQ1, 0), ([JR - 1], 0), (EQ1, 1), ([NLAST], 0), ([0], 0))
                            EQ1[2] = EQ1[0] + NLAST - 1
                            EQ1[3] = EQ1[2] + JR
                            cosgen(([JR], 0), ([1], 0), ([0.5], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[2]+1))
                            cosgen(([JR], 0), ([1], 0), ([0.0], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[3]+1))
                            s1merg(_TCOS, (EQ1, 2), ([JR], 0), (EQ1, 3), ([JR], 0), (EQ1, 0))
                            EQ1[1] = NLAST - 1
                            EQ1[2] = JR
                            EQ1[3] = JR
                            _p7 = 162
                        if _p7 == 162:
                            tri3(([MR], 0), _A, _BB, _C, (EQ1, 0), _B, _B2, _B3, _TCOS, _D, _W, _W2, _W3)
                            for I in range(1, MR + 1):
                                B_[oB+I] = B_[oB+I] + B2_[oB2+I] + B3_[oB3+I]
                            if NP == 3:
                                TCOS_[oTCOS+1] = 2.0
                                trix(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                            for I in range(1, MR + 1):
                                Q_[oQ+I+J*s1Q] = B_[oB+I] + 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                                B_[oB+I] = Q_[oQ+I+J*s1Q] + Q_[oQ+I+s1Q]
                            cosgen(([JR], 0), ([1], 0), ([FNUM], 0), ([0.5], 0), _TCOS)
                            trix(([JR], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                            for I in range(1, MR + 1):
                                Q_[oQ+I+s1Q] = Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + B_[oB+I]
                            _p1 = 188
                            _j = 188
                            break
                        break
                    if _j:
                        _j = 0; continue
                for I in range(1, MR + 1):
                    B_[oB+I] = Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + Q_[oQ+I+J*s1Q]
                if NROD == 0:
                    for I in range(1, MR + 1):
                        II = IP + I
                        B_[oB+I] = B_[oB+I] + P_[oP+II]
                else:
                    for I in range(1, MR + 1):
                        B_[oB+I] = B_[oB+I] + Q_[oQ+I+NLAST*s1Q] - Q_[oQ+I+JM2*s1Q]
                for I in range(1, MR + 1):
                    T = 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                    Q_[oQ+I+J*s1Q] = T
                    B2_[oB2+I] = Q_[oQ+I+NLAST*s1Q] + T
                    B3_[oB3+I] = Q_[oQ+I+s1Q] + T
                EQ1[0] = KR + 2*JR
                cosgen(([JR - 1], 0), ([1], 0), ([0.0], 0), ([1.0], 0), (TCOS_, oTCOS+EQ1[0]+1))
                EQ1[1] = EQ1[0] + JR
                TCOS_[oTCOS+EQ1[1]] = float(2*NP - 4)
                EQ1[3] = (NP - 1)*(3 - NP)
                EQ1[2] = EQ1[1] + 1 - EQ1[3]
                cosgen(([KR + JR + EQ1[3]], 0), ([1], 0), ([EQ1[3]/2.0], 0), ([1.0 - EQ1[3]], 0), (TCOS_, oTCOS+EQ1[2]))
                EQ1[3] = 1 - _idiv(NP, 3)
                s1merg(_TCOS, (EQ1, 0), ([JR - EQ1[3]], 0), ([EQ1[1] - EQ1[3]], 0), ([KR + JR + EQ1[3]], 0), ([0], 0))
                if NP == 3:
                    EQ1[0] = EQ1[0] - 1
                EQ1[1] = KR + JR
                EQ1[3] = EQ1[0] + EQ1[1]
                cosgen(([KR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[3]+1))
                EQ1[2] = EQ1[3] + KR
                cosgen(([JR], 0), ([1], 0), ([FNUM], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[2]+1))
                s1merg(_TCOS, (EQ1, 3), ([KR], 0), (EQ1, 2), ([JR], 0), (EQ1, 0))
                EQ1[3] = EQ1[2] + JR
                cosgen(([LR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[3]+1))
                s1merg(_TCOS, (EQ1, 2), ([JR], 0), (EQ1, 3), ([LR], 0), ([EQ1[0] + EQ1[1]], 0))
                cosgen(([KR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[2]+1))
                EQ1[2] = KR
                EQ1[3] = KR
                tri3(([MR], 0), _A, _BB, _C, (EQ1, 0), _B, _B2, _B3, _TCOS, _D, _W, _W2, _W3)
                for I in range(1, MR + 1):
                    B_[oB+I] = B_[oB+I] + B2_[oB2+I] + B3_[oB3+I]
                if NP == 3:
                    TCOS_[oTCOS+1] = 2.0
                    trix(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                for I in range(1, MR + 1):
                    Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                    B_[oB+I] = Q_[oQ+I+s1Q] + Q_[oQ+I+J*s1Q]
                cosgen(([JR], 0), ([1], 0), ([FNUM], 0), ([0.5], 0), _TCOS)
                trix(([JR], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                if JR == 1:
                    for I in range(1, MR + 1):
                        Q_[oQ+I+s1Q] = B_[oB+I]
                    _p1 = 188
                    continue
                for I in range(1, MR + 1):
                    Q_[oQ+I+s1Q] = Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + B_[oB+I]
            else:
                _p13 = 0
                while True:
                    if _p13 == 0:
                        for I in range(1, MR + 1):
                            II = IP + I
                            B3_[oB3+I] = 0.0
                            B_[oB+I] = Q_[oQ+I+s1Q] + P_[oP+II]
                            Q_[oQ+I+s1Q] = Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q]
                            B2_[oB2+I] = Q_[oQ+I+s1Q] + Q_[oQ+I+NLAST*s1Q]
                        EQ1[0] = KR + JR
                        EQ1[1] = EQ1[0] + JR
                        cosgen(([JR - 1], 0), ([1], 0), ([0.0], 0), ([1.0], 0), (TCOS_, oTCOS+EQ1[0]+1))
                        _t14 = NP
                        if _t14 == 1:
                            _p13 = 182
                            continue
                        if _t14 == 2:
                            _p13 = 183
                            continue
                        if _t14 == 3:
                            _p13 = 182
                            continue
                        _p13 = 182
                    if _p13 == 182:
                        TCOS_[oTCOS+EQ1[1]] = float(2*NP - 4)
                        cosgen(([KR], 0), ([1], 0), ([0.0], 0), ([1.0], 0), (TCOS_, oTCOS+EQ1[1]+1))
                        _p13 = 184
                        continue
                    if _p13 == 183:
                        cosgen(([KR + 1], 0), ([1], 0), ([0.5], 0), ([0.0], 0), (TCOS_, oTCOS+EQ1[1]))
                        _p13 = 184
                    if _p13 == 184:
                        EQ1[3] = 1 - _idiv(NP, 3)
                        s1merg(_TCOS, (EQ1, 0), ([JR - EQ1[3]], 0), ([EQ1[1] - EQ1[3]], 0), ([KR + EQ1[3]], 0), ([0], 0))
                        if NP == 3:
                            EQ1[0] = EQ1[0] - 1
                        EQ1[1] = KR
                        cosgen(([KR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[0]+1))
                        EQ1[3] = EQ1[0] + KR
                        cosgen(([LR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+EQ1[3]+1))
                        EQ1[2] = LR
                        EQ1[3] = 0
                        tri3(([MR], 0), _A, _BB, _C, (EQ1, 0), _B, _B2, _B3, _TCOS, _D, _W, _W2, _W3)
                        for I in range(1, MR + 1):
                            B_[oB+I] = B_[oB+I] + B2_[oB2+I]
                        if NP == 3:
                            TCOS_[oTCOS+1] = 2.0
                            trix(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                        for I in range(1, MR + 1):
                            Q_[oQ+I+s1Q] = Q_[oQ+I+s1Q] + B_[oB+I]
                    break
            _p1 = 188
        if _p1 == 188:
            J = NLAST - JR
            for I in range(1, MR + 1):
                B_[oB+I] = Q_[oQ+I+NLAST*s1Q] + Q_[oQ+I+J*s1Q]
            JM2 = NLAST - I2R
            if JR == 1:
                for I in range(1, MR + 1):
                    Q_[oQ+I+NLAST*s1Q] = 0.0
            else:
                if NROD == 0:
                    for I in range(1, MR + 1):
                        II = IP + I
                        Q_[oQ+I+NLAST*s1Q] = P_[oP+II]
                    IP = IP - MR
                    _p1 = 195
                    continue
                for I in range(1, MR + 1):
                    Q_[oQ+I+NLAST*s1Q] = Q_[oQ+I+NLAST*s1Q] - Q_[oQ+I+JM2*s1Q]
            _p1 = 195
        if _p1 == 195:
            cosgen(([KR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), _TCOS)
            cosgen(([LR], 0), ([1], 0), ([FNUM2], 0), ([0.5], 0), (TCOS_, oTCOS+KR+1))
            trix(([KR], 0), ([LR], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
            for I in range(1, MR + 1):
                Q_[oQ+I+NLAST*s1Q] = Q_[oQ+I+NLAST*s1Q] + B_[oB+I]
            NLASTP = NLAST
            while True:
                JSTEP = JR
                JR = I2R
                I2R = _idiv(I2R, 2)
                if JR == 0:
                    W_[oW+1] = float(IPSTOR)
                    return
                JSTART = 1 + JR
                KR = KR - JR
                if not NLAST + JR > N:
                    KR = KR - JR
                    NLAST = NLAST + JR
                    JSTOP = NLAST - JSTEP
                else:
                    JSTOP = NLAST - JR
                LR = KR - JR
                cosgen(([JR], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                _r15 = _drange(JSTART, JSTOP, JSTEP)
                for J in _r15:
                    JM2 = J - JR
                    JP2 = J + JR
                    if J == JR:
                        for I in range(1, MR + 1):
                            B_[oB+I] = Q_[oQ+I+J*s1Q] + Q_[oQ+I+JP2*s1Q]
                    else:
                        for I in range(1, MR + 1):
                            B_[oB+I] = Q_[oQ+I+J*s1Q] + Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                    if JR == 1:
                        for I in range(1, MR + 1):
                            Q_[oQ+I+J*s1Q] = 0.0
                    else:
                        JM1 = J - I2R
                        JP1 = J + I2R
                        for I in range(1, MR + 1):
                            Q_[oQ+I+J*s1Q] = 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                    trix(([JR], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                    for I in range(1, MR + 1):
                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                else: J = _r15.start + len(_r15)*_r15.step
                NROD = 1
                if NLAST + I2R <= N:
                    NROD = 0
                if NLASTP != NLAST:
                    _p1 = 188
                    _j = 188
                    break
                continue
            if _j:
                _j = 0; continue
        break
