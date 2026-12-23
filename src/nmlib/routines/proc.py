def proc(_ND, _BD, _NM1, _BM1, _NM2, _BM2, _NA, _AA, _X, _Y, _M, _A, _B, _C, _D, _W, _U):
    """Subsidiary to CBLKTR"""
    ND = _ND[0][_ND[1]]
    NM1 = _NM1[0][_NM1[1]]
    NM2 = _NM2[0][_NM2[1]]
    NA = _NA[0][_NA[1]]
    M = _M[0][_M[1]]
    DEN = complex(0.0, 0.0)
    J = MM = ID = IBR = M1 = M2 = IA = K = 0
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
    W_, oW_ = _W
    oW = oW_ - 1
    U_, oU_ = _U
    oU = oU_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            for J in range(1, M + 1):
                W_[oW+J] = X_[oX+J]
                Y_[oY+J] = W_[oW+J]
            MM = M - 1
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
                            _p1 = 125
                            _j = 125
                            break
                        _p2 = 106
                        continue
                    if _p2 == 106:
                        RT = BD_[oBD+ID]
                        ID = ID - 1
                        if ID == 0:
                            IBR = 1
                        D_[oD+M] = A_[oA+M]/(B_[oB+M] - RT)
                        W_[oW+M] = Y_[oY+M]/(B_[oB+M] - RT)
                        for J in range(2, MM + 1):
                            K = M - J
                            DEN = B_[oB+K+1] - RT - C_[oC+K+1]*D_[oD+K+2]
                            D_[oD+K+1] = A_[oA+K+1]/DEN
                            W_[oW+K+1] = (Y_[oY+K+1] - C_[oC+K+1]*W_[oW+K+2])/DEN
                        DEN = B_[oB+1] - RT - C_[oC+1]*D_[oD+2]
                        W_[oW+1] = complex(1.0, 0.0)
                        _t5 = abs(DEN)
                        if _t5 < 0:
                            _p2 = 108
                            continue
                        if _t5 == 0:
                            _p2 = 109
                            continue
                        _p2 = 108
                        continue
                    if _p2 == 108:
                        W_[oW+1] = (Y_[oY+1] - C_[oC+1]*W_[oW+2])/DEN
                        _p2 = 109
                    if _p2 == 109:
                        for J in range(2, M + 1):
                            W_[oW+J] = W_[oW+J] - D_[oD+J]*W_[oW+J-1]
                        _t6 = NA
                        if _t6 <= 0:
                            _p2 = 113
                            continue
                        _j = 102
                        break
                    if _p2 == 111:
                        for J in range(1, M + 1):
                            Y_[oY+J] = W_[oW+J]
                        IBR = 1
                        _j = 102
                        break
                    if _p2 == 113:
                        _t7 = M1
                        if _t7 <= 0:
                            _p2 = 114
                            continue
                        _p2 = 115
                        continue
                    if _p2 == 114:
                        _t8 = M2
                        if _t8 <= 0:
                            _p2 = 111
                            continue
                        _p2 = 120
                        continue
                    if _p2 == 115:
                        _t9 = M2
                        if _t9 <= 0:
                            _p2 = 117
                            continue
                        _p2 = 116
                        continue
                    if _p2 == 116:
                        _t10 = abs(BM1_[oBM1+M1]) - abs(BM2_[oBM2+M2])
                        if _t10 <= 0:
                            _p2 = 120
                            continue
                        _p2 = 117
                        continue
                    if _p2 == 117:
                        _t11 = IBR
                        if _t11 <= 0:
                            _p2 = 118
                            continue
                        _p2 = 119
                        continue
                    if _p2 == 118:
                        _t12 = abs(BM1_[oBM1+M1] - BD_[oBD+ID]) - abs(BM1_[oBM1+M1] - RT)
                        if _t12 < 0:
                            _p2 = 111
                            continue
                        _p2 = 119
                        continue
                    if _p2 == 119:
                        RT = RT - BM1_[oBM1+M1]
                        M1 = M1 - 1
                        _p2 = 123
                        continue
                    if _p2 == 120:
                        _t13 = IBR
                        if _t13 <= 0:
                            _p2 = 121
                            continue
                        _p2 = 122
                        continue
                    if _p2 == 121:
                        _t14 = abs(BM2_[oBM2+M2] - BD_[oBD+ID]) - abs(BM2_[oBM2+M2] - RT)
                        if _t14 < 0:
                            _p2 = 111
                            continue
                        _p2 = 122
                        continue
                    if _p2 == 122:
                        RT = RT - BM2_[oBM2+M2]
                        M2 = M2 - 1
                        _p2 = 123
                    if _p2 == 123:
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
            _p1 = 125
        if _p1 == 125:
            return
        break
