ONE = 1.0
ZERO = 0.0

def dqform(_M, _N, _Q, _LDQ, _WA):
    """Subsidiary to DNSQ and DNSQE"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LDQ = _LDQ[0][_LDQ[1]]
    I = J = JM1 = K = L = MINMN = NP1 = 0
    SUM = TEMP = 0.0
    Q_, oQ_ = _Q
    s1Q = LDQ
    oQ = oQ_ - s1Q - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    MINMN = min(M, N)
    if not MINMN < 2:
        for J in range(2, MINMN + 1):
            JM1 = J - 1
            for I in range(1, JM1 + 1):
                Q_[oQ+I+J*s1Q] = ZERO
    NP1 = N + 1
    if not M < NP1:
        for J in range(NP1, M + 1):
            for I in range(1, M + 1):
                Q_[oQ+I+J*s1Q] = ZERO
            Q_[oQ+J+J*s1Q] = ONE
    for L in range(1, MINMN + 1):
        K = MINMN - L + 1
        for I in range(K, M + 1):
            WA_[oWA+I] = Q_[oQ+I+K*s1Q]
            Q_[oQ+I+K*s1Q] = ZERO
        Q_[oQ+K+K*s1Q] = ONE
        if WA_[oWA+K] != ZERO:
            for J in range(K, M + 1):
                SUM = ZERO
                for I in range(K, M + 1):
                    SUM = SUM + Q_[oQ+I+J*s1Q]*WA_[oWA+I]
                TEMP = SUM/WA_[oWA+K]
                for I in range(K, M + 1):
                    Q_[oQ+I+J*s1Q] = Q_[oQ+I+J*s1Q] - TEMP*WA_[oWA+I]
    return
