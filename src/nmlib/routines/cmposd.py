from .._rt import _drange, _idiv
from .c1merg import c1merg
from .cmpcsg import cmpcsg
from .cmptrx import cmptrx

def cmposd(_MR, _NR, _ISTAG, _BA, _BB, _BC, _Q, _IDIMQ, _B, _W, _D, _TCOS, _P):
    """Subsidiary to CMGNBN"""
    MR = _MR[0][_MR[1]]
    NR = _NR[0][_NR[1]]
    ISTAG = _ISTAG[0][_ISTAG[1]]
    IDIMQ = _IDIMQ[0][_IDIMQ[1]]
    T = complex(0.0, 0.0)
    M = N = IP = IPSTOR = JSH = KR = IRREG = JSTSAV = I = LR = NUN = JST = 0
    JSP = L = NODD = J = JM1 = JP1 = JM2 = JP2 = JM3 = JP3 = NODDPR = IP1 = 0
    KRPI = IDEG = JDEG = 0
    FI = 0.0
    BA_, oBA_ = _BA
    oBA = oBA_ - 1
    BB_, oBB_ = _BB
    oBB = oBB_ - 1
    BC_, oBC_ = _BC
    oBC = oBC_ - 1
    Q_, oQ_ = _Q
    s1Q = IDIMQ
    oQ = oQ_ - s1Q - 1
    B_, oB_ = _B
    oB = oB_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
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
            M = MR
            N = NR
            FI = 1.0/ISTAG
            IP = -M
            IPSTOR = 0
            JSH = 0
            _t2 = ISTAG
            if _t2 == 1:
                _p1 = 101
                continue
            if _t2 == 2:
                _p1 = 102
                continue
            _p1 = 101
        if _p1 == 101:
            KR = 0
            IRREG = 1
            if N > 1:
                _p1 = 106
                continue
            TCOS_[oTCOS+1] = complex(0.0, 0.0)
            _p1 = 103
            continue
        if _p1 == 102:
            KR = 1
            JSTSAV = 1
            IRREG = 2
            if N > 1:
                _p1 = 106
                continue
            TCOS_[oTCOS+1] = complex(-1.0, 0.0)
            _p1 = 103
        if _p1 == 103:
            for I in range(1, M + 1):
                B_[oB+I] = Q_[oQ+I+s1Q]
            cmptrx(([1], 0), ([0], 0), ([M], 0), _BA, _BB, _BC, _B, _TCOS, _D, _W)
            for I in range(1, M + 1):
                Q_[oQ+I+s1Q] = B_[oB+I]
            W_[oW+1] = complex(float(IPSTOR), 0.0)
            return
        if _p1 == 106:
            LR = 0
            for I in range(1, M + 1):
                P_[oP+I] = complex(0.0, 0.0)
            NUN = N
            JST = 1
            JSP = N
            while True:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        L = 2*JST
                        NODD = 2 - 2*_idiv(NUN + 1, 2) + NUN
                        _t4 = NODD
                        if _t4 == 1:
                            _p3 = 110
                            continue
                        if _t4 == 2:
                            _p3 = 109
                            continue
                        _p3 = 109
                    if _p3 == 109:
                        JSP = JSP - L
                        _p3 = 111
                        continue
                    if _p3 == 110:
                        JSP = JSP - JST
                        if IRREG != 1:
                            JSP = JSP - L
                        _p3 = 111
                    if _p3 == 111:
                        cmpcsg(([JST], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                        if not L > JSP:
                            _r5 = _drange(L, JSP, L)
                            for J in _r5:
                                JM1 = J - JSH
                                JP1 = J + JSH
                                JM2 = J - JST
                                JP2 = J + JST
                                JM3 = JM2 - JSH
                                JP3 = JP2 + JSH
                                if JST == 1:
                                    for I in range(1, M + 1):
                                        B_[oB+I] = 2.0*Q_[oQ+I+J*s1Q]
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                                else:
                                    for I in range(1, M + 1):
                                        T = Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q] + Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                                        B_[oB+I] = T + Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM3*s1Q] - Q_[oQ+I+JP3*s1Q]
                                        Q_[oQ+I+J*s1Q] = T
                                cmptrx(([JST], 0), ([0], 0), ([M], 0), _BA, _BB, _BC, _B, _TCOS, _D, _W)
                                for I in range(1, M + 1):
                                    Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                            else: J = _r5.start + len(_r5)*_r5.step
                        _t6 = NODD
                        if _t6 == 1:
                            _p3 = 119
                            continue
                        if _t6 == 2:
                            _p3 = 136
                            continue
                        _p3 = 119
                    if _p3 == 119:
                        _t7 = IRREG
                        if _t7 == 1:
                            _p3 = 152
                            continue
                        if _t7 == 2:
                            _p3 = 120
                            continue
                        _p3 = 120
                    if _p3 == 120:
                        JSP = JSP + L
                        J = JSP
                        JM1 = J - JSH
                        JP1 = J + JSH
                        JM2 = J - JST
                        JP2 = J + JST
                        JM3 = JM2 - JSH
                        _t8 = ISTAG
                        if _t8 == 1:
                            _p3 = 123
                            continue
                        if _t8 == 2:
                            _p3 = 121
                            continue
                        _p3 = 121
                    if _p3 == 121:
                        if JST == 1:
                            for I in range(1, M + 1):
                                B_[oB+I] = Q_[oQ+I+J*s1Q]
                                Q_[oQ+I+J*s1Q] = complex(0.0, 0.0)
                            _p3 = 130
                            continue
                        _p3 = 123
                    if _p3 == 123:
                        _t9 = NODDPR
                        if _t9 == 1:
                            _p3 = 124
                            continue
                        if _t9 == 2:
                            _p3 = 126
                            continue
                        _p3 = 124
                    if _p3 == 124:
                        for I in range(1, M + 1):
                            IP1 = IP + I
                            B_[oB+I] = 0.5*(Q_[oQ+I+JM2*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JM3*s1Q]) + P_[oP+IP1] + Q_[oQ+I+J*s1Q]
                        _p3 = 128
                        continue
                    if _p3 == 126:
                        for I in range(1, M + 1):
                            B_[oB+I] = 0.5*(Q_[oQ+I+JM2*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JM3*s1Q]) + Q_[oQ+I+JP2*s1Q] - Q_[oQ+I+JP1*s1Q] + Q_[oQ+I+J*s1Q]
                        _p3 = 128
                    if _p3 == 128:
                        for I in range(1, M + 1):
                            Q_[oQ+I+J*s1Q] = 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                        _p3 = 130
                    if _p3 == 130:
                        cmptrx(([JST], 0), ([0], 0), ([M], 0), _BA, _BB, _BC, _B, _TCOS, _D, _W)
                        IP = IP + M
                        IPSTOR = max(IPSTOR, IP + M)
                        for I in range(1, M + 1):
                            IP1 = IP + I
                            P_[oP+IP1] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                            B_[oB+I] = Q_[oQ+I+JP2*s1Q] + P_[oP+IP1]
                        if LR == 0:
                            for I in range(1, JST + 1):
                                KRPI = KR + I
                                TCOS_[oTCOS+KRPI] = TCOS_[oTCOS+I]
                        else:
                            cmpcsg(([LR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), (TCOS_, oTCOS+JST+1))
                            c1merg(_TCOS, ([0], 0), ([JST], 0), ([JST], 0), ([LR], 0), ([KR], 0))
                        cmpcsg(([KR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), _TCOS)
                        cmptrx(([KR], 0), ([KR], 0), ([M], 0), _BA, _BB, _BC, _B, _TCOS, _D, _W)
                        for I in range(1, M + 1):
                            IP1 = IP + I
                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + B_[oB+I] + P_[oP+IP1]
                        LR = KR
                        KR = KR + L
                        _p3 = 152
                        continue
                    if _p3 == 136:
                        JSP = JSP + L
                        J = JSP
                        JM1 = J - JSH
                        JP1 = J + JSH
                        JM2 = J - JST
                        JP2 = J + JST
                        JM3 = JM2 - JSH
                        _t10 = IRREG
                        if _t10 == 1:
                            _p3 = 137
                            continue
                        if _t10 == 2:
                            _p3 = 138
                            continue
                        _p3 = 137
                    if _p3 == 137:
                        JSTSAV = JST
                        IDEG = JST
                        KR = L
                        _p3 = 139
                        continue
                    if _p3 == 138:
                        cmpcsg(([KR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), _TCOS)
                        cmpcsg(([LR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), (TCOS_, oTCOS+KR+1))
                        IDEG = KR
                        KR = KR + JST
                        _p3 = 139
                    if _p3 == 139:
                        if JST == 1:
                            IRREG = 2
                            for I in range(1, M + 1):
                                B_[oB+I] = Q_[oQ+I+J*s1Q]
                                Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q]
                        else:
                            _p11 = 0
                            while True:
                                if _p11 == 0:
                                    for I in range(1, M + 1):
                                        B_[oB+I] = Q_[oQ+I+J*s1Q] + 0.5*(Q_[oQ+I+JM2*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JM3*s1Q])
                                    _t12 = IRREG
                                    if _t12 == 1:
                                        _p11 = 143
                                        continue
                                    if _t12 == 2:
                                        _p11 = 145
                                        continue
                                    _p11 = 143
                                if _p11 == 143:
                                    for I in range(1, M + 1):
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q])
                                    IRREG = 2
                                    _p3 = 150
                                    _j = 150
                                    break
                                if _p11 == 145:
                                    _t13 = NODDPR
                                    if _t13 == 1:
                                        _p11 = 146
                                        continue
                                    if _t13 == 2:
                                        _p11 = 148
                                        continue
                                    _p11 = 146
                                if _p11 == 146:
                                    for I in range(1, M + 1):
                                        IP1 = IP + I
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + P_[oP+IP1]
                                    IP = IP - M
                                    _p3 = 150
                                    _j = 150
                                    break
                                if _p11 == 148:
                                    for I in range(1, M + 1):
                                        Q_[oQ+I+J*s1Q] = Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q]
                                break
                            if _j:
                                _j = 0; continue
                        _p3 = 150
                    if _p3 == 150:
                        cmptrx(([IDEG], 0), ([LR], 0), ([M], 0), _BA, _BB, _BC, _B, _TCOS, _D, _W)
                        for I in range(1, M + 1):
                            Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] + B_[oB+I]
                        _p3 = 152
                    if _p3 == 152:
                        NUN = _idiv(NUN, 2)
                        NODDPR = NODD
                        JSH = JST
                        JST = 2*JST
                        if NUN >= 2:
                            _j = 108
                            break
                    break
                if _j:
                    _j = 0; continue
                break
            J = JSP
            for I in range(1, M + 1):
                B_[oB+I] = Q_[oQ+I+J*s1Q]
            _t14 = IRREG
            if _t14 == 1:
                _p1 = 154
                continue
            if _t14 == 2:
                _p1 = 155
                continue
            _p1 = 154
        if _p1 == 154:
            cmpcsg(([JST], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
            IDEG = JST
            _p1 = 156
            continue
        if _p1 == 155:
            KR = LR + JST
            cmpcsg(([KR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), _TCOS)
            cmpcsg(([LR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), (TCOS_, oTCOS+KR+1))
            IDEG = KR
            _p1 = 156
        if _p1 == 156:
            cmptrx(([IDEG], 0), ([LR], 0), ([M], 0), _BA, _BB, _BC, _B, _TCOS, _D, _W)
            JM1 = J - JSH
            JP1 = J + JSH
            _t15 = IRREG
            if _t15 == 1:
                _p1 = 157
                continue
            if _t15 == 2:
                _p1 = 159
                continue
            _p1 = 157
        if _p1 == 157:
            for I in range(1, M + 1):
                Q_[oQ+I+J*s1Q] = 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q]) + B_[oB+I]
            _p1 = 164
            continue
        if _p1 == 159:
            _t16 = NODDPR
            if _t16 == 1:
                _p1 = 160
                continue
            if _t16 == 2:
                _p1 = 162
                continue
            _p1 = 160
        if _p1 == 160:
            for I in range(1, M + 1):
                IP1 = IP + I
                Q_[oQ+I+J*s1Q] = P_[oP+IP1] + B_[oB+I]
            IP = IP - M
            _p1 = 164
            continue
        if _p1 == 162:
            for I in range(1, M + 1):
                Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] + B_[oB+I]
            _p1 = 164
        if _p1 == 164:
            JST = _idiv(JST, 2)
            JSH = _idiv(JST, 2)
            NUN = 2*NUN
            if NUN > N:
                W_[oW+1] = complex(float(IPSTOR), 0.0)
                return
            _r17 = _drange(JST, N, L)
            for J in _r17:
                _p18 = 0
                while True:
                    if _p18 == 0:
                        JM1 = J - JSH
                        JP1 = J + JSH
                        JM2 = J - JST
                        JP2 = J + JST
                        if not J > JST:
                            for I in range(1, M + 1):
                                B_[oB+I] = Q_[oQ+I+J*s1Q] + Q_[oQ+I+JP2*s1Q]
                        else:
                            if not JP2 <= N:
                                for I in range(1, M + 1):
                                    B_[oB+I] = Q_[oQ+I+J*s1Q] + Q_[oQ+I+JM2*s1Q]
                                if JST < JSTSAV:
                                    IRREG = 1
                                _t19 = IRREG
                                if _t19 == 1:
                                    _p18 = 170
                                    continue
                                if _t19 == 2:
                                    _p18 = 171
                                    continue
                            for I in range(1, M + 1):
                                B_[oB+I] = Q_[oQ+I+J*s1Q] + Q_[oQ+I+JM2*s1Q] + Q_[oQ+I+JP2*s1Q]
                        _p18 = 170
                    if _p18 == 170:
                        cmpcsg(([JST], 0), ([1], 0), ([0.5], 0), ([0.0], 0), _TCOS)
                        IDEG = JST
                        JDEG = 0
                        _p18 = 172
                        continue
                    if _p18 == 171:
                        if J + L > N:
                            LR = LR - JST
                        KR = JST + LR
                        cmpcsg(([KR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), _TCOS)
                        cmpcsg(([LR], 0), ([JSTSAV], 0), ([0.0], 0), ([FI], 0), (TCOS_, oTCOS+KR+1))
                        IDEG = KR
                        JDEG = LR
                        _p18 = 172
                    if _p18 == 172:
                        cmptrx(([IDEG], 0), ([JDEG], 0), ([M], 0), _BA, _BB, _BC, _B, _TCOS, _D, _W)
                        if not JST > 1:
                            for I in range(1, M + 1):
                                Q_[oQ+I+J*s1Q] = B_[oB+I]
                        else:
                            _p20 = 0
                            while True:
                                if _p20 == 0:
                                    if JP2 > N:
                                        _p20 = 177
                                        continue
                                    _p20 = 175
                                if _p20 == 175:
                                    for I in range(1, M + 1):
                                        Q_[oQ+I+J*s1Q] = 0.5*(Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q] - Q_[oQ+I+JP1*s1Q]) + B_[oB+I]
                                    _j = 182
                                    break
                                if _p20 == 177:
                                    _t21 = IRREG
                                    if _t21 == 1:
                                        _p20 = 175
                                        continue
                                    if _t21 == 2:
                                        _p20 = 178
                                        continue
                                    _p20 = 178
                                if _p20 == 178:
                                    if not J + JSH > N:
                                        for I in range(1, M + 1):
                                            IP1 = IP + I
                                            Q_[oQ+I+J*s1Q] = B_[oB+I] + P_[oP+IP1]
                                        IP = IP - M
                                        _j = 182
                                        break
                                    for I in range(1, M + 1):
                                        Q_[oQ+I+J*s1Q] = B_[oB+I] + Q_[oQ+I+J*s1Q] - Q_[oQ+I+JM1*s1Q]
                                break
                            if _j: break
                    break
                if _j:
                    _j = 0; continue
            else: J = _r17.start + len(_r17)*_r17.step
            L = _idiv(L, 2)
            _p1 = 164
            continue
        break
