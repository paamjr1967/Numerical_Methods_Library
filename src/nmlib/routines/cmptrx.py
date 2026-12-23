from .._rt import _idiv

def cmptrx(_IDEGBR, _IDEGCR, _M, _A, _B, _C, _Y, _TCOS, _D, _W):
    """Subsidiary to CMGNBN"""
    IDEGBR = _IDEGBR[0][_IDEGBR[1]]
    IDEGCR = _IDEGCR[0][_IDEGCR[1]]
    M = _M[0][_M[1]]
    X = XX = Z = complex(0.0, 0.0)
    KB = KC = MM1 = L = LINT = K = I = IP = 0
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    TCOS_, oTCOS_ = _TCOS
    oTCOS = oTCOS_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    MM1 = M - 1
    KB = IDEGBR + 1
    KC = IDEGCR + 1
    L = _idiv(KB, KC)
    LINT = 1
    for K in range(1, IDEGBR + 1):
        X = TCOS_[oTCOS+K]
        if K == L:
            I = IDEGBR + LINT
            XX = X - TCOS_[oTCOS+I]
            _r1 = range(1, M + 1)
            for I in _r1:
                W_[oW+I] = Y_[oY+I]
                Y_[oY+I] = XX*Y_[oY+I]
            else: I = _r1.start + len(_r1)*_r1.step
        Z = 1.0/(B_[oB+1] - X)
        D_[oD+1] = C_[oC+1]*Z
        Y_[oY+1] = Y_[oY+1]*Z
        _r2 = range(2, MM1 + 1)
        for I in _r2:
            Z = 1.0/(B_[oB+I] - X - A_[oA+I]*D_[oD+I-1])
            D_[oD+I] = C_[oC+I]*Z
            Y_[oY+I] = (Y_[oY+I] - A_[oA+I]*Y_[oY+I-1])*Z
        else: I = _r2.start + len(_r2)*_r2.step
        Z = B_[oB+M] - X - A_[oA+M]*D_[oD+MM1]
        if abs(Z) == 0.0:
            Y_[oY+M] = complex(0.0, 0.0)
        else:
            Y_[oY+M] = (Y_[oY+M] - A_[oA+M]*Y_[oY+MM1])/Z
        for IP in range(1, MM1 + 1):
            I = M - IP
            Y_[oY+I] = Y_[oY+I] - D_[oD+I]*Y_[oY+I+1]
        if K == L:
            _r3 = range(1, M + 1)
            for I in _r3:
                Y_[oY+I] = Y_[oY+I] + W_[oW+I]
            else: I = _r3.start + len(_r3)*_r3.step
            LINT = LINT + 1
            L = _idiv(LINT*KB, KC)
    return
