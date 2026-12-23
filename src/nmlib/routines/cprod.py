def cprod(_ND, _BD, _NM1, _BM1, _NM2, _BM2, _NA, _AA, _X, _YY, _M, _A, _B, _C, _D, _W, _Y):
    """Subsidiary to BLKTRI"""
    ND = _ND[0][_ND[1]]
    NM1 = _NM1[0][_NM1[1]]
    NM2 = _NM2[0][_NM2[1]]
    NA = _NA[0][_NA[1]]
    M = _M[0][_M[1]]
    CRT = DEN = Y1 = Y2 = complex(0.0, 0.0)
    J = MM = ID = M1 = M2 = IA = IFLG = K = 0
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
    W_, oW_ = _W
    oW = oW_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            for J in range(1, M + 1):
                Y_[oY+J] = complex(X_[oX+J], 0.0)
            MM = M - 1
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
                            _p2 = 109
                            continue
                        _p2 = 103
                        continue
                    if _p2 == 103:
                        CRT = BD_[oBD+ID]
                        ID = ID - 1
                        D_[oD+M] = A_[oA+M]/(B_[oB+M] - CRT)
                        W_[oW+M] = Y_[oY+M]/(B_[oB+M] - CRT)
                        for J in range(2, MM + 1):
                            K = M - J
                            DEN = B_[oB+K+1] - CRT - C_[oC+K+1]*D_[oD+K+2]
                            D_[oD+K+1] = A_[oA+K+1]/DEN
                            W_[oW+K+1] = (Y_[oY+K+1] - C_[oC+K+1]*W_[oW+K+2])/DEN
                        DEN = B_[oB+1] - CRT - C_[oC+1]*D_[oD+2]
                        _t4 = abs(DEN)
                        if _t4 < 0:
                            _p2 = 105
                            continue
                        if _t4 == 0:
                            _p2 = 106
                            continue
                        _p2 = 105
                        continue
                    if _p2 == 105:
                        Y_[oY+1] = (Y_[oY+1] - C_[oC+1]*W_[oW+2])/DEN
                        _p2 = 107
                        continue
                    if _p2 == 106:
                        Y_[oY+1] = complex(1.0, 0.0)
                        _p2 = 107
                    if _p2 == 107:
                        for J in range(2, M + 1):
                            Y_[oY+J] = W_[oW+J] - D_[oD+J]*Y_[oY+J-1]
                        _p2 = 109
                    if _p2 == 109:
                        _t5 = M1
                        if _t5 <= 0:
                            _p2 = 110
                            continue
                        _p2 = 112
                        continue
                    if _p2 == 110:
                        _t6 = M2
                        if _t6 <= 0:
                            _p2 = 121
                            continue
                        _p2 = 111
                        continue
                    if _p2 == 111:
                        RT = BM2_[oBM2+M2]
                        M2 = M2 - 1
                        _p2 = 117
                        continue
                    if _p2 == 112:
                        _t7 = M2
                        if _t7 <= 0:
                            _p2 = 113
                            continue
                        _p2 = 114
                        continue
                    if _p2 == 113:
                        RT = BM1_[oBM1+M1]
                        M1 = M1 - 1
                        _p2 = 117
                        continue
                    if _p2 == 114:
                        _t8 = abs(BM1_[oBM1+M1]) - abs(BM2_[oBM2+M2])
                        if _t8 <= 0:
                            _p2 = 116
                            continue
                        _p2 = 115
                        continue
                    if _p2 == 115:
                        RT = BM1_[oBM1+M1]
                        M1 = M1 - 1
                        _p2 = 117
                        continue
                    if _p2 == 116:
                        RT = BM2_[oBM2+M2]
                        M2 = M2 - 1
                        _p2 = 117
                    if _p2 == 117:
                        Y1 = (B_[oB+1] - RT)*Y_[oY+1] + C_[oC+1]*Y_[oY+2]
                        _t9 = MM - 2
                        if _t9 < 0:
                            _p2 = 120
                            continue
                        _p2 = 118
                        continue
                    if _p2 == 118:
                        for J in range(2, MM + 1):
                            Y2 = A_[oA+J]*Y_[oY+J-1] + (B_[oB+J] - RT)*Y_[oY+J] + C_[oC+J]*Y_[oY+J+1]
                            Y_[oY+J-1] = Y1
                            Y1 = Y2
                        _p2 = 120
                    if _p2 == 120:
                        Y_[oY+M] = A_[oA+M]*Y_[oY+M-1] + (B_[oB+M] - RT)*Y_[oY+M]
                        Y_[oY+M-1] = Y1
                        IFLG = 1
                        _j = 102
                        break
                    if _p2 == 121:
                        _t10 = IA
                        if _t10 <= 0:
                            _p2 = 124
                            continue
                        _p2 = 122
                        continue
                    if _p2 == 122:
                        RT = AA_[oAA+IA]
                        IA = IA - 1
                        IFLG = 1
                        for J in range(1, M + 1):
                            Y_[oY+J] = RT*Y_[oY+J]
                        _p2 = 124
                    if _p2 == 124:
                        _t11 = IFLG
                        if _t11 <= 0:
                            _p1 = 125
                            _j = 125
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
            _p1 = 125
        if _p1 == 125:
            for J in range(1, M + 1):
                YY_[oYY+J] = Y_[oY+J].real
            return
        break
