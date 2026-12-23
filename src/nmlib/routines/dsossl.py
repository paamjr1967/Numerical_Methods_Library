def dsossl(_K, _N, _L, _X, _C, _B, _M):
    """Subsidiary to DSOS"""
    K = _K[0][_K[1]]
    N = _N[0][_N[1]]
    L = _L[0][_L[1]]
    M = _M[0][_M[1]]
    J = JKM = KJ = KM = KM1 = KMM1 = KN = LK = NP1 = 0
    XMAX = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    NP1 = N + 1
    KM1 = K - 1
    LK = KM1
    if L == K:
        LK = K
    KN = M
    for KJ in range(1, KM1 + 1):
        KMM1 = K - KJ
        KM = KMM1 + 1
        XMAX = 0.0
        KN = KN - NP1 + KMM1
        if not KM > LK:
            JKM = KN
            for J in range(KM, LK + 1):
                JKM = JKM + 1
                XMAX = XMAX + C_[oC+JKM]*X_[oX+J]
        if not L <= K:
            JKM = KN + L - KMM1
            XMAX = XMAX + C_[oC+JKM]*X_[oX+L]
        X_[oX+KMM1] = XMAX + B_[oB+KMM1]
    return
