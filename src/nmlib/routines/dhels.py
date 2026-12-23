from .daxpy import daxpy

def dhels(_A, _LDA, _N, _Q, _B):
    """Internal routine for DGMRES."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    C = S = T = T1 = T2 = 0.0
    IQ = K = KB = KP1 = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    _r1 = range(1, N + 1)
    for K in _r1:
        KP1 = K + 1
        IQ = 2*(K - 1) + 1
        C = Q_[oQ+IQ]
        S = Q_[oQ+IQ+1]
        T1 = B_[oB+K]
        T2 = B_[oB+KP1]
        B_[oB+K] = C*T1 - S*T2
        B_[oB+KP1] = S*T1 + C*T2
    else: K = _r1.start + len(_r1)*_r1.step
    for KB in range(1, N + 1):
        K = N + 1 - KB
        B_[oB+K] = B_[oB+K]/A_[oA+K+K*s1A]
        T = -B_[oB+K]
        daxpy(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
    return
