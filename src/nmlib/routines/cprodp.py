def cprodp(_ND, _BD, _NM1, _BM1, _NM2, _BM2, _NA, _AA, _X, _YY, _M, _A, _B, _C, _D, _U, _Y):
    """Subsidiary to BLKTRI"""
    ND = _ND[0][_ND[1]]
    NM1 = _NM1[0][_NM1[1]]
    NM2 = _NM2[0][_NM2[1]]
    NA = _NA[0][_NA[1]]
    M = _M[0][_M[1]]
    V = DEN = BH = YM = AM = Y1 = Y2 = YH = CRT = complex(0.0, 0.0)
    J = MM = MM2 = ID = M1 = M2 = IA = IFLG = K = 0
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
    YY_, oYY_ = _YY
    oYY = oYY_ - 1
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
    Y_, oY_ = _Y
    oY = oY_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            for J in range(1, M + 1):
                Y_[oY+J] = complex(X_[oX+J], 0.0)
            MM = M - 1
            MM2 = M - 2
            ID = ND
            M1 = NM1
            M2 = NM2
            IA = NA
            while True:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        IFLG = 0
                        _t3 = ID
                        if _t3 <= 0:
                            _p2 = 111
                            continue
                        _p2 = 103
                        continue
                    if _p2 == 103:
                        CRT = BD_[oBD+ID]
                        ID = ID - 1
                        IFLG = 1
                        BH = B_[oB+M] - CRT
                        YM = Y_[oY+M]
                        DEN = B_[oB+1] - CRT
                        D_[oD+1] = C_[oC+1]/DEN
                        U_[oU+1] = A_[oA+1]/DEN
                        Y_[oY+1] = Y_[oY+1]/DEN
                        V = complex(C_[oC+M], 0.0)
                        _t4 = MM2 - 2
                        if _t4 < 0:
                            _p2 = 106
                            continue
                        _p2 = 104
                        continue
                    if _p2 == 104:
                        for J in range(2, MM2 + 1):
                            DEN = B_[oB+J] - CRT - A_[oA+J]*D_[oD+J-1]
                            D_[oD+J] = C_[oC+J]/DEN
                            U_[oU+J] = -(A_[oA+J]*U_[oU+J-1]/DEN)
                            Y_[oY+J] = (Y_[oY+J] - A_[oA+J]*Y_[oY+J-1])/DEN
                            BH = BH - V*U_[oU+J-1]
                            YM = YM - V*Y_[oY+J-1]
                            V = -(V*D_[oD+J-1])
                        _p2 = 106
                    if _p2 == 106:
                        DEN = B_[oB+M-1] - CRT - A_[oA+M-1]*D_[oD+M-2]
                        D_[oD+M-1] = (C_[oC+M-1] - A_[oA+M-1]*U_[oU+M-2])/DEN
                        Y_[oY+M-1] = (Y_[oY+M-1] - A_[oA+M-1]*Y_[oY+M-2])/DEN
                        AM = A_[oA+M] - V*D_[oD+M-2]
                        BH = BH - V*U_[oU+M-2]
                        YM = YM - V*Y_[oY+M-2]
                        DEN = BH - AM*D_[oD+M-1]
                        _t5 = abs(DEN)
                        if _t5 < 0:
                            _p2 = 107
                            continue
                        if _t5 == 0:
                            _p2 = 108
                            continue
                        _p2 = 107
                        continue
                    if _p2 == 107:
                        Y_[oY+M] = (YM - AM*Y_[oY+M-1])/DEN
                        _p2 = 109
                        continue
                    if _p2 == 108:
                        Y_[oY+M] = complex(1.0, 0.0)
                        _p2 = 109
                    if _p2 == 109:
                        Y_[oY+M-1] = Y_[oY+M-1] - D_[oD+M-1]*Y_[oY+M]
                        for J in range(2, MM + 1):
                            K = M - J
                            Y_[oY+K] = Y_[oY+K] - D_[oD+K]*Y_[oY+K+1] - U_[oU+K]*Y_[oY+M]
                        _p2 = 111
                    if _p2 == 111:
                        _t6 = M1
                        if _t6 <= 0:
                            _p2 = 112
                            continue
                        _p2 = 114
                        continue
                    if _p2 == 112:
                        _t7 = M2
                        if _t7 <= 0:
                            _p2 = 123
                            continue
                        _p2 = 113
                        continue
                    if _p2 == 113:
                        RT = BM2_[oBM2+M2]
                        M2 = M2 - 1
                        _p2 = 119
                        continue
                    if _p2 == 114:
                        _t8 = M2
                        if _t8 <= 0:
                            _p2 = 115
                            continue
                        _p2 = 116
                        continue
                    if _p2 == 115:
                        RT = BM1_[oBM1+M1]
                        M1 = M1 - 1
                        _p2 = 119
                        continue
                    if _p2 == 116:
                        _t9 = abs(BM1_[oBM1+M1]) - abs(BM2_[oBM2+M2])
                        if _t9 <= 0:
                            _p2 = 118
                            continue
                        _p2 = 117
                        continue
                    if _p2 == 117:
                        RT = BM1_[oBM1+M1]
                        M1 = M1 - 1
                        _p2 = 119
                        continue
                    if _p2 == 118:
                        RT = BM2_[oBM2+M2]
                        M2 = M2 - 1
                        _p2 = 119
                    if _p2 == 119:
                        YH = Y_[oY+1]
                        Y1 = (B_[oB+1] - RT)*Y_[oY+1] + C_[oC+1]*Y_[oY+2] + A_[oA+1]*Y_[oY+M]
                        _t10 = MM - 2
                        if _t10 < 0:
                            _p2 = 122
                            continue
                        _p2 = 120
                        continue
                    if _p2 == 120:
                        for J in range(2, MM + 1):
                            Y2 = A_[oA+J]*Y_[oY+J-1] + (B_[oB+J] - RT)*Y_[oY+J] + C_[oC+J]*Y_[oY+J+1]
                            Y_[oY+J-1] = Y1
                            Y1 = Y2
                        _p2 = 122
                    if _p2 == 122:
                        Y_[oY+M] = A_[oA+M]*Y_[oY+M-1] + (B_[oB+M] - RT)*Y_[oY+M] + C_[oC+M]*YH
                        Y_[oY+M-1] = Y1
                        IFLG = 1
                        _j = 102
                        break
                    if _p2 == 123:
                        _t11 = IA
                        if _t11 <= 0:
                            _p2 = 126
                            continue
                        _p2 = 124
                        continue
                    if _p2 == 124:
                        RT = AA_[oAA+IA]
                        IA = IA - 1
                        IFLG = 1
                        for J in range(1, M + 1):
                            Y_[oY+J] = RT*Y_[oY+J]
                        _p2 = 126
                    if _p2 == 126:
                        _t12 = IFLG
                        if _t12 <= 0:
                            _p1 = 127
                            _j = 127
                            break
                        _j = 102
                        break
                    break
                if _j in (102,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 127
        if _p1 == 127:
            for J in range(1, M + 1):
                YY_[oYY+J] = Y_[oY+J].real
            return
        break
