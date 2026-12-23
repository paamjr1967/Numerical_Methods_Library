from .._rt import _idiv

def cmptr3(_M, _A, _B, _C, _K, _Y1, _Y2, _Y3, _TCOS, _D, _W1, _W2, _W3):
    """Subsidiary to CMGNBN"""
    M = _M[0][_M[1]]
    X = XX = Z = complex(0.0, 0.0)
    K1P1 = K2P1 = K3P1 = K4P1 = MM1 = K1 = K2 = K3 = K4 = K2K3K4 = L1 = L2 = 0
    L3 = LINT1 = LINT2 = LINT3 = KINT1 = KINT2 = KINT3 = N = I = IP = 0
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    K_, oK_ = _K
    oK = oK_ - 1
    Y1_, oY1_ = _Y1
    oY1 = oY1_ - 1
    Y2_, oY2_ = _Y2
    oY2 = oY2_ - 1
    Y3_, oY3_ = _Y3
    oY3 = oY3_ - 1
    TCOS_, oTCOS_ = _TCOS
    oTCOS = oTCOS_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    W1_, oW1_ = _W1
    oW1 = oW1_ - 1
    W2_, oW2_ = _W2
    oW2 = oW2_ - 1
    W3_, oW3_ = _W3
    oW3 = oW3_ - 1
    _j = 0
    MM1 = M - 1
    K1 = K_[oK+1]
    K2 = K_[oK+2]
    K3 = K_[oK+3]
    K4 = K_[oK+4]
    K1P1 = K1 + 1
    K2P1 = K2 + 1
    K3P1 = K3 + 1
    K4P1 = K4 + 1
    K2K3K4 = K2 + K3 + K4
    if K2K3K4 != 0:
        L1 = _idiv(K1P1, K2P1)
        L2 = _idiv(K1P1, K3P1)
        L3 = _idiv(K1P1, K4P1)
        LINT1 = 1
        LINT2 = 1
        LINT3 = 1
        KINT1 = K1
        KINT2 = KINT1 + K2
        KINT3 = KINT2 + K3
    for N in range(1, K1 + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                X = TCOS_[oTCOS+N]
                if K2K3K4 != 0:
                    if N == L1:
                        _r2 = range(1, M + 1)
                        for I in _r2:
                            W1_[oW1+I] = Y1_[oY1+I]
                        else: I = _r2.start + len(_r2)*_r2.step
                    if N == L2:
                        _r3 = range(1, M + 1)
                        for I in _r3:
                            W2_[oW2+I] = Y2_[oY2+I]
                        else: I = _r3.start + len(_r3)*_r3.step
                    if N != L3:
                        _p1 = 107
                        continue
                    _r4 = range(1, M + 1)
                    for I in _r4:
                        W3_[oW3+I] = Y3_[oY3+I]
                    else: I = _r4.start + len(_r4)*_r4.step
                _p1 = 107
            if _p1 == 107:
                Z = 1.0/(B_[oB+1] - X)
                D_[oD+1] = C_[oC+1]*Z
                Y1_[oY1+1] = Y1_[oY1+1]*Z
                Y2_[oY2+1] = Y2_[oY2+1]*Z
                Y3_[oY3+1] = Y3_[oY3+1]*Z
                _r5 = range(2, M + 1)
                for I in _r5:
                    Z = 1.0/(B_[oB+I] - X - A_[oA+I]*D_[oD+I-1])
                    D_[oD+I] = C_[oC+I]*Z
                    Y1_[oY1+I] = (Y1_[oY1+I] - A_[oA+I]*Y1_[oY1+I-1])*Z
                    Y2_[oY2+I] = (Y2_[oY2+I] - A_[oA+I]*Y2_[oY2+I-1])*Z
                    Y3_[oY3+I] = (Y3_[oY3+I] - A_[oA+I]*Y3_[oY3+I-1])*Z
                else: I = _r5.start + len(_r5)*_r5.step
                for IP in range(1, MM1 + 1):
                    I = M - IP
                    Y1_[oY1+I] = Y1_[oY1+I] - D_[oD+I]*Y1_[oY1+I+1]
                    Y2_[oY2+I] = Y2_[oY2+I] - D_[oD+I]*Y2_[oY2+I+1]
                    Y3_[oY3+I] = Y3_[oY3+I] - D_[oD+I]*Y3_[oY3+I+1]
                if K2K3K4 != 0:
                    if N == L1:
                        I = LINT1 + KINT1
                        XX = X - TCOS_[oTCOS+I]
                        _r6 = range(1, M + 1)
                        for I in _r6:
                            Y1_[oY1+I] = XX*Y1_[oY1+I] + W1_[oW1+I]
                        else: I = _r6.start + len(_r6)*_r6.step
                        LINT1 = LINT1 + 1
                        L1 = _idiv(LINT1*K1P1, K2P1)
                    if N == L2:
                        I = LINT2 + KINT2
                        XX = X - TCOS_[oTCOS+I]
                        _r7 = range(1, M + 1)
                        for I in _r7:
                            Y2_[oY2+I] = XX*Y2_[oY2+I] + W2_[oW2+I]
                        else: I = _r7.start + len(_r7)*_r7.step
                        LINT2 = LINT2 + 1
                        L2 = _idiv(LINT2*K1P1, K3P1)
                    if N != L3:
                        _j = 115
                        break
                    I = LINT3 + KINT3
                    XX = X - TCOS_[oTCOS+I]
                    _r8 = range(1, M + 1)
                    for I in _r8:
                        Y3_[oY3+I] = XX*Y3_[oY3+I] + W3_[oW3+I]
                    else: I = _r8.start + len(_r8)*_r8.step
                    LINT3 = LINT3 + 1
                    L3 = _idiv(LINT3*K1P1, K4P1)
            break
        if _j:
            _j = 0; continue
    return
