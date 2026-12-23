from .._rt import sqrt

ONE = 1.0

def r1mpyq(_M, _N, _A, _LDA, _V, _W):
    """Subsidiary to SNSQ and SNSQE"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LDA = _LDA[0][_LDA[1]]
    I = J = NMJ = NM1 = 0
    COS = SIN = TEMP = 0.0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    V_, oV_ = _V
    oV = oV_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    NM1 = N - 1
    if NM1 < 1:
        return
    for NMJ in range(1, NM1 + 1):
        J = N - NMJ
        if abs(V_[oV+J]) > ONE:
            COS = ONE/V_[oV+J]
        if abs(V_[oV+J]) > ONE:
            SIN = sqrt(ONE - COS*COS)
        if abs(V_[oV+J]) <= ONE:
            SIN = V_[oV+J]
        if abs(V_[oV+J]) <= ONE:
            COS = sqrt(ONE - SIN*SIN)
        for I in range(1, M + 1):
            TEMP = COS*A_[oA+I+J*s1A] - SIN*A_[oA+I+N*s1A]
            A_[oA+I+N*s1A] = SIN*A_[oA+I+J*s1A] + COS*A_[oA+I+N*s1A]
            A_[oA+I+J*s1A] = TEMP
    _r1 = range(1, NM1 + 1)
    for J in _r1:
        if abs(W_[oW+J]) > ONE:
            COS = ONE/W_[oW+J]
        if abs(W_[oW+J]) > ONE:
            SIN = sqrt(ONE - COS*COS)
        if abs(W_[oW+J]) <= ONE:
            SIN = W_[oW+J]
        if abs(W_[oW+J]) <= ONE:
            COS = sqrt(ONE - SIN*SIN)
        for I in range(1, M + 1):
            TEMP = COS*A_[oA+I+J*s1A] + SIN*A_[oA+I+N*s1A]
            A_[oA+I+N*s1A] = -(SIN*A_[oA+I+J*s1A]) + COS*A_[oA+I+N*s1A]
            A_[oA+I+J*s1A] = TEMP
    else: J = _r1.start + len(_r1)*_r1.step
    return
