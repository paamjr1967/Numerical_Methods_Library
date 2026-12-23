from .._rt import _drange, _idiv
from .c1merg import c1merg
from .cmpcsg import cmpcsg
from .cmptr3 import cmptr3
from .cmptrx import cmptrx

def cmposn(_M, _N, _ISTAG, _MIXBND, _A, _BB, _C, _Q, _IDIMQ, _B, _B2, _B3, _W, _W2, _W3, _D, _TCOS, _P):
    """Subsidiary to CMGNBN"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    ISTAG = _ISTAG[0][_ISTAG[1]]
    MIXBND = _MIXBND[0][_MIXBND[1]]
    IDIMQ = _IDIMQ[0][_IDIMQ[1]]
    FI = T = complex(0.0, 0.0)
    FISTAG = FNUM = FDEN = 0.0
    MR = IP = IPSTOR = I2R = JR = NR = NLAST = KR = LR = I = NROD = JSTART = 0
    JSTOP = I2RBY2 = J = JP1 = JP2 = JP3 = JM1 = JM2 = JM3 = NRODPR = II = I1 = 0
    I2 = JR2 = NLASTP = JSTEP = 0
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
            FISTAG = float(3 - ISTAG)
            FNUM = 1.0/ISTAG
            FDEN = 0.5*(ISTAG - 1)
            MR = M
            IP = -MR
            IPSTOR = 0
            I2R = 1
            JR = 2
            NR = N
            NLAST = N
            KR = 1
            LR = 0
            _t2 = ISTAG
            if _t2 == 1:
                _p1 = 101
                continue
            if _t2 == 2:
                _p1 = 103
                continue
            _p1 = 101
        if _p1 == 101:
            for I in range(1, MR + 1):
                Q_[oQ+I+N*s1Q] = 0.5*Q_[oQ+I+N*s1Q]
            _t3 = MIXBND
            if _t3 == 1:
                _p1 = 103
                continue
            if _t3 == 2:
                _p1 = 104
                continue
            _p1 = 103
        if _p1 == 103:
            if N <= 3:
                _p1 = 155
                continue
            _p1 = 104
        if _p1 == 104:
            JR = 2*I2R
            NROD = 1
            if _idiv(NR, 2)*2 == NR:
                NROD = 0
            _t4 = MIXBND
            if _t4 == 1:
                _p1 = 105
                continue
            if _t4 == 2:
                _p1 = 106
                continue
            _p1 = 105
        if _p1 == 105:
            JSTART = 1
            _p1 = 107
            continue
        if _p1 == 106:
            JSTART = JR
            NROD = 1 - NROD
            _p1 = 107
        if _p1 == 107:
            JSTOP = NLAST - JR
            if NROD == 0:
                JSTOP = JSTOP - I2R
            cmpcsg(([I2R], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
            I2RBY2 = _idiv(I2R, 2)
            if not JSTOP >= JSTART:
                J = JR
            else:
                _r5 = _drange(JSTART, JSTOP, JR)
                for J in _r5:
                    JP1 = J + I2RBY2
                    JP2 = J + I2R
                    JP3 = JP2 + I2RBY2
                    JM1 = J - I2RBY2
                    JM2 = J - I2R
                    JM3 = JM2 - I2RBY2
                    if J == 1:
                        JM1 = JP1
                        JM2 = JP2
                        JM3 = JP3
                    if I2R == 1:
                        if J == 1:
                            JM2 = JP2
                        for I in range(1, MR + 1):
                            B_[oB+I] = 2.0*Q_[oQ+I+J*s1Q]
                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                    else:
                        for I in range(1, MR + 1):
                            FI = Q_[oQ+I+J*s1Q]
                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q] + Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                            B_[oB+I] = FI + Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM3*s1Q] - Q_[oQ+I+JP3*s1Q]
                    cmptrx(([I2R], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                    for I in range(1, MR + 1):
                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                else: J = _r5.start + len(_r5)*_r5.step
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
                                B_[oB+I] = FISTAG*Q_[oQ+I+J*s1Q]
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
                            if LR != 0:
                                cmpcsg(([LR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+KR+1))
                                _p6 = 126
                                continue
                            for I in range(1, MR + 1):
                                B_[oB+I] = FISTAG*B_[oB+I]
                        _p6 = 126
                    if _p6 == 126:
                        cmpcsg(([KR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), _TCOS)
                        cmptrx(([KR], 0), ([LR], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                        for I in range(1, MR + 1):
                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                        KR = KR + I2R
                    break
            else:
                _p7 = 0
                while True:
                    if _p7 == 0:
                        JP1 = J + I2RBY2
                        JP2 = J + I2R
                        if I2R == 1:
                            _p8 = 0
                            while True:
                                if _p8 == 0:
                                    for I in range(1, MR + 1):
                                        B_[oB+I] = Q_[oQ+I+J*s1Q]
                                    cmptrx(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    IP = 0
                                    IPSTOR = MR
                                    _t9 = ISTAG
                                    if _t9 == 1:
                                        _p8 = 133
                                        continue
                                    if _t9 == 2:
                                        _p8 = 130
                                        continue
                                    _p8 = 130
                                if _p8 == 130:
                                    for I in range(1, MR + 1):
                                        P_[oP+I] = B_[oB+I]
                                        B_[oB+I] = B_[oB+I] + Q_[oQ+I+N*s1Q]
                                    TCOS_[oTCOS+1] = complex(1.0, 0.0)
                                    TCOS_[oTCOS+2] = complex(0.0, 0.0)
                                    cmptrx(([1], 0), ([1], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    for I in range(1, MR + 1):
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + P_[oP+I] + B_[oB+I]
                                    _p7 = 150
                                    _j = 150
                                    break
                                if _p8 == 133:
                                    for I in range(1, MR + 1):
                                        P_[oP+I] = B_[oB+I]
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + 2.0*Q_[oQ+I+JP2*s1Q] + 3.0*B_[oB+I]
                                break
                            if _j:
                                _j = 0; continue
                        else:
                            _p10 = 0
                            while True:
                                if _p10 == 0:
                                    for I in range(1, MR + 1):
                                        B_[oB+I] = Q_[oQ+I+J*s1Q] + 0.5*(Q_[oQ+I+JM2*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JM3*s1Q])
                                    if NRODPR == 0:
                                        for I in range(1, MR + 1):
                                            II = IP + I
                                            B_[oB+I] = B_[oB+I] + P_[oP+II]
                                    else:
                                        for I in range(1, MR + 1):
                                            B_[oB+I] = B_[oB+I] + Q_[oQ+I+JP2*s1Q] - Q_[oQ+I+JP1*s1Q]
                                    cmptrx(([I2R], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    IP = IP + MR
                                    IPSTOR = max(IPSTOR, IP + MR)
                                    for I in range(1, MR + 1):
                                        II = IP + I
                                        P_[oP+II] = B_[oB+I] + 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                                        B_[oB+I] = P_[oP+II] + Q_[oQ+I+JP2*s1Q]
                                    if LR != 0:
                                        cmpcsg(([LR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+I2R+1))
                                        c1merg(_TCOS, ([0], 0), ([I2R], 0), ([I2R], 0), ([LR], 0), ([KR], 0))
                                    else:
                                        for I in range(1, I2R + 1):
                                            II = KR + I
                                            TCOS_[oTCOS+II] = TCOS_[oTCOS+I]
                                    cmpcsg(([KR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), _TCOS)
                                    if LR == 0:
                                        _t11 = ISTAG
                                        if _t11 == 1:
                                            _p10 = 146
                                            continue
                                        if _t11 == 2:
                                            _p10 = 145
                                            continue
                                    _p10 = 145
                                if _p10 == 145:
                                    cmptrx(([KR], 0), ([KR], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    _p10 = 148
                                    continue
                                if _p10 == 146:
                                    for I in range(1, MR + 1):
                                        B_[oB+I] = FISTAG*B_[oB+I]
                                    _p10 = 148
                                if _p10 == 148:
                                    for I in range(1, MR + 1):
                                        II = IP + I
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + P_[oP+II] + B_[oB+I]
                                break
                        _p7 = 150
                    if _p7 == 150:
                        LR = KR
                        KR = KR + JR
                    break
            _t12 = MIXBND
            if _t12 == 1:
                _p1 = 152
                continue
            if _t12 == 2:
                _p1 = 153
                continue
            _p1 = 152
        if _p1 == 152:
            NR = _idiv(NLAST - 1, JR) + 1
            if NR <= 3:
                _p1 = 155
                continue
            _p1 = 154
            continue
        if _p1 == 153:
            NR = _idiv(NLAST, JR)
            if NR <= 1:
                _p1 = 192
                continue
            _p1 = 154
        if _p1 == 154:
            I2R = JR
            NRODPR = NROD
            _p1 = 104
            continue
        if _p1 == 155:
            J = 1 + JR
            JM1 = J - I2R
            JP1 = J + I2R
            JM2 = NLAST - I2R
            if NR != 2:
                _p13 = 0
                while True:
                    if _p13 == 0:
                        if LR == 0:
                            _p14 = 0
                            while True:
                                if _p14 == 0:
                                    if N == 3:
                                        _p15 = 0
                                        while True:
                                            if _p15 == 0:
                                                _t16 = ISTAG
                                                if _t16 == 1:
                                                    _p15 = 156
                                                    continue
                                                if _t16 == 2:
                                                    _p14 = 168
                                                    _j = 168
                                                    break
                                                _p15 = 156
                                            if _p15 == 156:
                                                for I in range(1, MR + 1):
                                                    B_[oB+I] = Q_[oQ+I+2*s1Q]
                                                TCOS_[oTCOS+1] = complex(0.0, 0.0)
                                                cmptrx(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                                for I in range(1, MR + 1):
                                                    Q_[oQ+I+2*s1Q] = B_[oB+I]
                                                    B_[oB+I] = 4.0*B_[oB+I] + Q_[oQ+I+s1Q] + 2.0*Q_[oQ+I+3*s1Q]
                                                TCOS_[oTCOS+1] = complex(-2.0, 0.0)
                                                TCOS_[oTCOS+2] = complex(2.0, 0.0)
                                                I1 = 2
                                                I2 = 0
                                                cmptrx(([I1], 0), ([I2], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                                for I in range(1, MR + 1):
                                                    Q_[oQ+I+2*s1Q] = Q_[oQ+I+2*s1Q] + B_[oB+I]
                                                    B_[oB+I] = Q_[oQ+I+s1Q] + 2.0*Q_[oQ+I+2*s1Q]
                                                TCOS_[oTCOS+1] = complex(0.0, 0.0)
                                                cmptrx(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                                for I in range(1, MR + 1):
                                                    Q_[oQ+I+s1Q] = B_[oB+I]
                                                JR = 1
                                                I2R = 0
                                                _p1 = 194
                                                _j = 194
                                                break
                                            break
                                        if _j in (168,):
                                            _j = 0; continue
                                        if _j: break
                                    _t17 = ISTAG
                                    if _t17 == 1:
                                        _p14 = 162
                                        continue
                                    if _t17 == 2:
                                        _p13 = 170
                                        _j = 170
                                        break
                                    _p14 = 162
                                if _p14 == 162:
                                    for I in range(1, MR + 1):
                                        B_[oB+I] = Q_[oQ+I+J*s1Q] + 0.5*Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + Q_[oQ+I+NLAST*s1Q] - Q_[oQ+I+JM2*s1Q]
                                    cmpcsg(([JR], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                                    cmptrx(([JR], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    for I in range(1, MR + 1):
                                        Q_[oQ+I+J*s1Q] = 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q]) + B_[oB+I]
                                        B_[oB+I] = Q_[oQ+I+s1Q] + 2.0*Q_[oQ+I+NLAST*s1Q] + 4.0*Q_[oQ+I+J*s1Q]
                                    JR2 = 2*JR
                                    cmpcsg(([JR], 0), ([1], 0), ([0.0], 0), ([0.0], 0), _TCOS)
                                    for I in range(1, JR + 1):
                                        I1 = JR + I
                                        I2 = JR + 1 - I
                                        TCOS_[oTCOS+I1] = -TCOS_[oTCOS+I2]
                                    cmptrx(([JR2], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    for I in range(1, MR + 1):
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                                        B_[oB+I] = Q_[oQ+I+s1Q] + 2.0*Q_[oQ+I+J*s1Q]
                                    cmpcsg(([JR], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                                    cmptrx(([JR], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                                    for I in range(1, MR + 1):
                                        Q_[oQ+I+s1Q] = 0.5*Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + B_[oB+I]
                                    _p1 = 194
                                    _j = 194
                                    break
                                if _p14 == 168:
                                    for I in range(1, MR + 1):
                                        B_[oB+I] = Q_[oQ+I+2*s1Q]
                                        Q_[oQ+I+2*s1Q] = complex(0.0, 0.0)
                                        B2_[oB2+I] = Q_[oQ+I+3*s1Q]
                                        B3_[oB3+I] = Q_[oQ+I+s1Q]
                                    JR = 1
                                    I2R = 0
                                    J = 2
                                    _p13 = 177
                                    _j = 177
                                    break
                                break
                            if _j in (170, 177,):
                                _j = 0; continue
                            if _j: break
                        _p13 = 170
                    if _p13 == 170:
                        for I in range(1, MR + 1):
                            B_[oB+I] = 0.5*Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + Q_[oQ+I+J*s1Q]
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
                            B3_[oB3+I] = Q_[oQ+I+s1Q] + 2.0*T
                        _p13 = 177
                    if _p13 == 177:
                        EQ1[0] = KR + 2*JR - 1
                        EQ1[1] = KR + JR
                        TCOS_[oTCOS+EQ1[0]+1] = complex(-2.0, 0.0)
                        EQ1[3] = EQ1[0] + 3 - ISTAG
                        cmpcsg(([EQ1[1] + ISTAG - 2], 0), ([1], 0), ([0.0], 0), ([FNUM], 0), (TCOS_, oTCOS+EQ1[3]))
                        EQ1[3] = EQ1[0] + EQ1[1] + 1
                        cmpcsg(([JR - 1], 0), ([1], 0), ([0.0], 0), ([1.0], 0), (TCOS_, oTCOS+EQ1[3]))
                        c1merg(_TCOS, (EQ1, 0), (EQ1, 1), ([EQ1[0] + EQ1[1]], 0), ([JR - 1], 0), ([0], 0))
                        EQ1[2] = EQ1[0] + EQ1[1] + LR
                        cmpcsg(([JR], 0), ([1], 0), ([0.5], 0), ([0.0], 0), (TCOS_, oTCOS+EQ1[2]+1))
                        EQ1[3] = EQ1[2] + JR + 1
                        cmpcsg(([KR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+EQ1[3]))
                        c1merg(_TCOS, (EQ1, 2), ([JR], 0), ([EQ1[2] + JR], 0), ([KR], 0), (EQ1, 0))
                        if LR != 0:
                            cmpcsg(([LR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+EQ1[3]))
                            c1merg(_TCOS, (EQ1, 2), ([JR], 0), ([EQ1[2] + JR], 0), ([LR], 0), ([EQ1[2] - LR], 0))
                            cmpcsg(([KR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+EQ1[3]))
                        EQ1[2] = KR
                        EQ1[3] = KR
                        cmptr3(([MR], 0), _A, _BB, _C, (EQ1, 0), _B, _B2, _B3, _TCOS, _D, _W, _W2, _W3)
                        for I in range(1, MR + 1):
                            B_[oB+I] = B_[oB+I] + B2_[oB2+I] + B3_[oB3+I]
                        TCOS_[oTCOS+1] = complex(2.0, 0.0)
                        cmptrx(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                        for I in range(1, MR + 1):
                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                            B_[oB+I] = Q_[oQ+I+s1Q] + 2.0*Q_[oQ+I+J*s1Q]
                        cmpcsg(([JR], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                        cmptrx(([JR], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                        if JR == 1:
                            for I in range(1, MR + 1):
                                Q_[oQ+I+s1Q] = B_[oB+I]
                            _p1 = 194
                            _j = 194
                            break
                        for I in range(1, MR + 1):
                            Q_[oQ+I+s1Q] = 0.5*Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q] + B_[oB+I]
                        _p1 = 194
                        _j = 194
                        break
                    break
                if _j:
                    _j = 0; continue
            if N == 2:
                for I in range(1, MR + 1):
                    B_[oB+I] = Q_[oQ+I+s1Q]
                TCOS_[oTCOS+1] = complex(0.0, 0.0)
                cmptrx(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                for I in range(1, MR + 1):
                    Q_[oQ+I+s1Q] = B_[oB+I]
                    B_[oB+I] = 2.0*(Q_[oQ+I+2*s1Q] + B_[oB+I])*FISTAG
                TCOS_[oTCOS+1] = complex(-FISTAG, 0.0)
                TCOS_[oTCOS+2] = complex(2.0, 0.0)
                cmptrx(([2], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                for I in range(1, MR + 1):
                    Q_[oQ+I+s1Q] = Q_[oQ+I+s1Q] + B_[oB+I]
                JR = 1
                I2R = 0
                _p1 = 194
                continue
            for I in range(1, MR + 1):
                II = IP + I
                B3_[oB3+I] = complex(0.0, 0.0)
                B_[oB+I] = Q_[oQ+I+s1Q] + 2.0*P_[oP+II]
                Q_[oQ+I+s1Q] = 0.5*Q_[oQ+I+s1Q] - Q_[oQ+I+JM1*s1Q]
                B2_[oB2+I] = 2.0*(Q_[oQ+I+s1Q] + Q_[oQ+I+NLAST*s1Q])
            EQ1[0] = KR + JR - 1
            TCOS_[oTCOS+EQ1[0]+1] = complex(-2.0, 0.0)
            EQ1[3] = EQ1[0] + 3 - ISTAG
            cmpcsg(([KR + ISTAG - 2], 0), ([1], 0), ([0.0], 0), ([FNUM], 0), (TCOS_, oTCOS+EQ1[3]))
            EQ1[3] = EQ1[0] + KR + 1
            cmpcsg(([JR - 1], 0), ([1], 0), ([0.0], 0), ([1.0], 0), (TCOS_, oTCOS+EQ1[3]))
            c1merg(_TCOS, (EQ1, 0), ([KR], 0), ([EQ1[0] + KR], 0), ([JR - 1], 0), ([0], 0))
            cmpcsg(([KR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+EQ1[0]+1))
            EQ1[1] = KR
            EQ1[3] = EQ1[0] + EQ1[1] + 1
            cmpcsg(([LR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+EQ1[3]))
            EQ1[2] = LR
            EQ1[3] = 0
            cmptr3(([MR], 0), _A, _BB, _C, (EQ1, 0), _B, _B2, _B3, _TCOS, _D, _W, _W2, _W3)
            for I in range(1, MR + 1):
                B_[oB+I] = B_[oB+I] + B2_[oB2+I]
            TCOS_[oTCOS+1] = complex(2.0, 0.0)
            cmptrx(([1], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
            for I in range(1, MR + 1):
                Q_[oQ+I+s1Q] = Q_[oQ+I+s1Q] + B_[oB+I]
            _p1 = 194
            continue
        if _p1 == 192:
            for I in range(1, MR + 1):
                B_[oB+I] = Q_[oQ+I+NLAST*s1Q]
            _p1 = 196
            continue
        if _p1 == 194:
            J = NLAST - JR
            for I in range(1, MR + 1):
                B_[oB+I] = Q_[oQ+I+NLAST*s1Q] + Q_[oQ+I+J*s1Q]
            _p1 = 196
        if _p1 == 196:
            JM2 = NLAST - I2R
            if JR == 1:
                for I in range(1, MR + 1):
                    Q_[oQ+I+NLAST*s1Q] = complex(0.0, 0.0)
            else:
                if NROD == 0:
                    for I in range(1, MR + 1):
                        II = IP + I
                        Q_[oQ+I+NLAST*s1Q] = P_[oP+II]
                    IP = IP - MR
                    _p1 = 202
                    continue
                for I in range(1, MR + 1):
                    Q_[oQ+I+NLAST*s1Q] = Q_[oQ+I+NLAST*s1Q] - Q_[oQ+I+JM2*s1Q]
            _p1 = 202
        if _p1 == 202:
            cmpcsg(([KR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), _TCOS)
            cmpcsg(([LR], 0), ([1], 0), ([0.5], 0), ([FDEN], 0), (TCOS_, oTCOS+KR+1))
            if LR == 0:
                for I in range(1, MR + 1):
                    B_[oB+I] = FISTAG*B_[oB+I]
            cmptrx(([KR], 0), ([LR], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
            for I in range(1, MR + 1):
                Q_[oQ+I+NLAST*s1Q] = Q_[oQ+I+NLAST*s1Q] + B_[oB+I]
            NLASTP = NLAST
            while True:
                _p18 = 0
                while True:
                    if _p18 == 0:
                        JSTEP = JR
                        JR = I2R
                        I2R = _idiv(I2R, 2)
                        if JR == 0:
                            W_[oW+1] = complex(float(IPSTOR), 0.0)
                            return
                        _t19 = MIXBND
                        if _t19 == 1:
                            _p18 = 207
                            continue
                        if _t19 == 2:
                            _p18 = 208
                            continue
                        _p18 = 207
                    if _p18 == 207:
                        JSTART = 1 + JR
                        _p18 = 209
                        continue
                    if _p18 == 208:
                        JSTART = JR
                        _p18 = 209
                    if _p18 == 209:
                        KR = KR - JR
                        if not NLAST + JR > N:
                            KR = KR - JR
                            NLAST = NLAST + JR
                            JSTOP = NLAST - JSTEP
                        else:
                            JSTOP = NLAST - JR
                        LR = KR - JR
                        cmpcsg(([JR], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                        _r20 = _drange(JSTART, JSTOP, JSTEP)
                        for J in _r20:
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
                                    Q_[oQ+I+J*s1Q] = complex(0.0, 0.0)
                            else:
                                JM1 = J - I2R
                                JP1 = J + I2R
                                for I in range(1, MR + 1):
                                    Q_[oQ+I+J*s1Q] = 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                            cmptrx(([JR], 0), ([0], 0), ([MR], 0), _A, _BB, _C, _B, _TCOS, _D, _W)
                            for I in range(1, MR + 1):
                                Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                        else: J = _r20.start + len(_r20)*_r20.step
                        NROD = 1
                        if NLAST + I2R <= N:
                            NROD = 0
                        if NLASTP != NLAST:
                            _p1 = 194
                            _j = 194
                            break
                        _j = 206
                        break
                    break
                if _j in (206,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
        break
