def procp(_ND, _BD, _NM1, _BM1, _NM2, _BM2, _NA, _AA, _X, _Y, _M, _A, _B, _C, _D, _U, _W):
    """Subsidiary to CBLKTR"""
    ND = _ND[0][_ND[1]]
    NM1 = _NM1[0][_NM1[1]]
    NM2 = _NM2[0][_NM2[1]]
    NA = _NA[0][_NA[1]]
    M = _M[0][_M[1]]
    DEN = YM = V = BH = AM = complex(0.0, 0.0)
    J = MM = MM2 = ID = IBR = M1 = M2 = IA = K = 0
    RT = 0.0
    BD_, oBD_ = _BD
    oBD = oBD_ - 1
    BM1_, oBM1_ = _BM1
    oBM1 = oBM1_ - 1
    BM2_, oBM2_ = _BM2
    oBM2 = oBM2_ - 1
    AA_, oAA_ = _AA
    oAA = oAA_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    U_, oU_ = _U
    oU = oU_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            for J in range(1, M + 1):
                Y_[oY+J] = X_[oX+J]
                W_[oW+J] = Y_[oY+J]
            MM = M - 1
            MM2 = M - 2
            ID = ND
            IBR = 0
            M1 = NM1
            M2 = NM2
            IA = NA
            while True:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        _t3 = IA
                        if _t3 <= 0:
                            _p2 = 105
                            continue
                        _p2 = 103
                        continue
                    if _p2 == 103:
                        RT = AA_[oAA+IA]
                        if ND == 0:
                            RT = -RT
                        IA = IA - 1
                        for J in range(1, M + 1):
                            Y_[oY+J] = RT*W_[oW+J]
                        _p2 = 105
                    if _p2 == 105:
                        _t4 = ID
                        if _t4 <= 0:
                            _p1 = 128
                            _j = 128
                            break
                        _p2 = 106
                        continue
                    if _p2 == 106:
                        RT = BD_[oBD+ID]
                        ID = ID - 1
                        if ID == 0:
                            IBR = 1
                        BH = B_[oB+M] - RT
                        YM = Y_[oY+M]
                        DEN = B_[oB+1] - RT
                        D_[oD+1] = C_[oC+1]/DEN
                        U_[oU+1] = A_[oA+1]/DEN
                        W_[oW+1] = Y_[oY+1]/DEN
                        V = C_[oC+M]
                        _t5 = MM2 - 2
                        if _t5 < 0:
                            _p2 = 109
                            continue
                        _p2 = 107
                        continue
                    if _p2 == 107:
                        for J in range(2, MM2 + 1):
                            DEN = B_[oB+J] - RT - A_[oA+J]*D_[oD+J-1]
                            D_[oD+J] = C_[oC+J]/DEN
                            U_[oU+J] = -(A_[oA+J]*U_[oU+J-1]/DEN)
                            W_[oW+J] = (Y_[oY+J] - A_[oA+J]*W_[oW+J-1])/DEN
                            BH = BH - V*U_[oU+J-1]
                            YM = YM - V*W_[oW+J-1]
                            V = -(V*D_[oD+J-1])
                        _p2 = 109
                    if _p2 == 109:
                        DEN = B_[oB+M-1] - RT - A_[oA+M-1]*D_[oD+M-2]
                        D_[oD+M-1] = (C_[oC+M-1] - A_[oA+M-1]*U_[oU+M-2])/DEN
                        W_[oW+M-1] = (Y_[oY+M-1] - A_[oA+M-1]*W_[oW+M-2])/DEN
                        AM = A_[oA+M] - V*D_[oD+M-2]
                        BH = BH - V*U_[oU+M-2]
                        YM = YM - V*W_[oW+M-2]
                        DEN = BH - AM*D_[oD+M-1]
                        _t6 = abs(DEN)
                        if _t6 < 0:
                            _p2 = 110
                            continue
                        if _t6 == 0:
                            _p2 = 111
                            continue
                        _p2 = 110
                        continue
                    if _p2 == 110:
                        W_[oW+M] = (YM - AM*W_[oW+M-1])/DEN
                        _p2 = 112
                        continue
                    if _p2 == 111:
                        W_[oW+M] = complex(1.0, 0.0)
                        _p2 = 112
                    if _p2 == 112:
                        W_[oW+M-1] = W_[oW+M-1] - D_[oD+M-1]*W_[oW+M]
                        for J in range(2, MM + 1):
                            K = M - J
                            W_[oW+K] = W_[oW+K] - D_[oD+K]*W_[oW+K+1] - U_[oU+K]*W_[oW+M]
                        _t7 = NA
                        if _t7 <= 0:
                            _p2 = 116
                            continue
                        _j = 102
                        break
                    if _p2 == 114:
                        for J in range(1, M + 1):
                            Y_[oY+J] = W_[oW+J]
                        IBR = 1
                        _j = 102
                        break
                    if _p2 == 116:
                        _t8 = M1
                        if _t8 <= 0:
                            _p2 = 117
                            continue
                        _p2 = 118
                        continue
                    if _p2 == 117:
                        _t9 = M2
                        if _t9 <= 0:
                            _p2 = 114
                            continue
                        _p2 = 123
                        continue
                    if _p2 == 118:
                        _t10 = M2
                        if _t10 <= 0:
                            _p2 = 120
                            continue
                        _p2 = 119
                        continue
                    if _p2 == 119:
                        _t11 = abs(BM1_[oBM1+M1]) - abs(BM2_[oBM2+M2])
                        if _t11 <= 0:
                            _p2 = 123
                            continue
                        _p2 = 120
                        continue
                    if _p2 == 120:
                        _t12 = IBR
                        if _t12 <= 0:
                            _p2 = 121
                            continue
                        _p2 = 122
                        continue
                    if _p2 == 121:
                        _t13 = abs(BM1_[oBM1+M1] - BD_[oBD+ID]) - abs(BM1_[oBM1+M1] - RT)
                        if _t13 < 0:
                            _p2 = 114
                            continue
                        _p2 = 122
                        continue
                    if _p2 == 122:
                        RT = RT - BM1_[oBM1+M1]
                        M1 = M1 - 1
                        _p2 = 126
                        continue
                    if _p2 == 123:
                        _t14 = IBR
                        if _t14 <= 0:
                            _p2 = 124
                            continue
                        _p2 = 125
                        continue
                    if _p2 == 124:
                        _t15 = abs(BM2_[oBM2+M2] - BD_[oBD+ID]) - abs(BM2_[oBM2+M2] - RT)
                        if _t15 < 0:
                            _p2 = 114
                            continue
                        _p2 = 125
                        continue
                    if _p2 == 125:
                        RT = RT - BM2_[oBM2+M2]
                        M2 = M2 - 1
                        _p2 = 126
                    if _p2 == 126:
                        for J in range(1, M + 1):
                            Y_[oY+J] = Y_[oY+J] + RT*W_[oW+J]
                        _j = 102
                        break
                    break
                if _j in (102,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 128
        if _p1 == 128:
            return
        break
