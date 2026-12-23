from .._rt import sqrt

def dheqr(_A, _LDA, _N, _Q, _INFO, _IJOB):
    """Internal routine for DGMRES."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    INFO_, oINFO = _INFO
    IJOB = _IJOB[0][_IJOB[1]]
    C = S = T = T1 = T2 = 0.0
    I = IQ = J = K = KM1 = KP1 = NM1 = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    if IJOB > 1:
        NM1 = N - 1
        for K in range(1, NM1 + 1):
            I = 2*(K - 1) + 1
            T1 = A_[oA+K+N*s1A]
            T2 = A_[oA+K+N*s1A+1]
            C = Q_[oQ+I]
            S = Q_[oQ+I+1]
            A_[oA+K+N*s1A] = C*T1 - S*T2
            A_[oA+K+N*s1A+1] = S*T1 + C*T2
        INFO_[oINFO] = 0
        T1 = A_[oA+N+N*s1A]
        T2 = A_[oA+N+N*s1A+1]
        if T2 == 0.0:
            C = 1.0
            S = 0.0
        elif abs(T2) >= abs(T1):
            T = T1/T2
            S = -(1.0/sqrt(1.0 + T*T))
            C = -(S*T)
        else:
            T = T2/T1
            C = 1.0/sqrt(1.0 + T*T)
            S = -(C*T)
        IQ = 2*N - 1
        Q_[oQ+IQ] = C
        Q_[oQ+IQ+1] = S
        A_[oA+N+N*s1A] = C*T1 - S*T2
        if A_[oA+N+N*s1A] == 0.0:
            INFO_[oINFO] = N
        return
    INFO_[oINFO] = 0
    for K in range(1, N + 1):
        KM1 = K - 1
        KP1 = K + 1
        if not KM1 < 1:
            for J in range(1, KM1 + 1):
                I = 2*(J - 1) + 1
                T1 = A_[oA+J+K*s1A]
                T2 = A_[oA+J+K*s1A+1]
                C = Q_[oQ+I]
                S = Q_[oQ+I+1]
                A_[oA+J+K*s1A] = C*T1 - S*T2
                A_[oA+J+K*s1A+1] = S*T1 + C*T2
        IQ = 2*KM1 + 1
        T1 = A_[oA+K+K*s1A]
        T2 = A_[oA+KP1+K*s1A]
        if T2 == 0.0:
            C = 1.0
            S = 0.0
        elif abs(T2) >= abs(T1):
            T = T1/T2
            S = -(1.0/sqrt(1.0 + T*T))
            C = -(S*T)
        else:
            T = T2/T1
            C = 1.0/sqrt(1.0 + T*T)
            S = -(C*T)
        Q_[oQ+IQ] = C
        Q_[oQ+IQ+1] = S
        A_[oA+K+K*s1A] = C*T1 - S*T2
        if A_[oA+K+K*s1A] == 0.0:
            INFO_[oINFO] = K
    return
