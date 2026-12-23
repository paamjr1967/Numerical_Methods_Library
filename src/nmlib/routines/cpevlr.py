def cpevlr(_N, _M, _A, _X, _C):
    """Subsidiary to CPZERO"""
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    X = _X[0][_X[1]]
    NP1 = J = MINI = I = 0
    CI = CIM1 = 0.0
    A_, oA_ = _A
    oA = oA_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    NP1 = N + 1
    for J in range(1, NP1 + 1):
        CI = 0.0
        CIM1 = A_[oA+J]
        MINI = min(M + 1, N + 2 - J)
        for I in range(1, MINI + 1):
            if J != 1:
                CI = C_[oC+I]
            if I != 1:
                CIM1 = C_[oC+I-1]
            C_[oC+I] = CIM1 + X*CI
    return
