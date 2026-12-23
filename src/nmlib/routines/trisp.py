def trisp(_N, _A, _B, _C, _D, _U, _Z):
    """Subsidiary to SEPELI"""
    N = _N[0][_N[1]]
    BN = V = DEN = AN = 0.0
    NM2 = J = NM1 = K = 0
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
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    BN = B_[oB+N]
    D_[oD+1] = A_[oA+2]/B_[oB+1]
    V = A_[oA+1]
    U_[oU+1] = C_[oC+N]/B_[oB+1]
    NM2 = N - 2
    for J in range(2, NM2 + 1):
        DEN = B_[oB+J] - C_[oC+J-1]*D_[oD+J-1]
        D_[oD+J] = A_[oA+J+1]/DEN
        U_[oU+J] = -(C_[oC+J-1]*U_[oU+J-1]/DEN)
        BN = BN - V*U_[oU+J-1]
        V = -(V*D_[oD+J-1])
    DEN = B_[oB+N-1] - C_[oC+N-2]*D_[oD+N-2]
    D_[oD+N-1] = (A_[oA+N] - C_[oC+N-2]*U_[oU+N-2])/DEN
    AN = C_[oC+N-1] - V*D_[oD+N-2]
    BN = BN - V*U_[oU+N-2]
    DEN = BN - AN*D_[oD+N-1]
    Z_[oZ+N] = 1.0
    Z_[oZ+N-1] = -D_[oD+N-1]
    NM1 = N - 1
    for J in range(2, NM1 + 1):
        K = N - J
        Z_[oZ+K] = -(D_[oD+K]*Z_[oZ+K+1]) - U_[oU+K]*Z_[oZ+N]
    return
