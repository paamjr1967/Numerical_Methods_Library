from .._rt import _idiv
from .cmposd import cmposd
from .cmposn import cmposn

def cmposp(_M, _N, _A, _BB, _C, _Q, _IDIMQ, _B, _B2, _B3, _W, _W2, _W3, _D, _TCOS, _P):
    """Subsidiary to CMGNBN"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    IDIMQ = _IDIMQ[0][_IDIMQ[1]]
    S = T = complex(0.0, 0.0)
    MR = NR = NRM1 = J = NRPJ = I = LH = NRMJ = IPSTOR = 0
    A_, oA_ = _A
    oA = oA_ - 1
    BB_, oBB_ = _BB
    oBB = oBB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    Q_, oQ_ = _Q
    s1Q = IDIMQ
    oQ = oQ_ - s1Q - 1
    B_, oB_ = _B
    oB = oB_ - 1
    B2_, oB2_ = _B2
    oB2 = oB2_ - 1
    B3_, oB3_ = _B3
    oB3 = oB3_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    W2_, oW2_ = _W2
    oW2 = oW2_ - 1
    W3_, oW3_ = _W3
    oW3 = oW3_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    TCOS_, oTCOS_ = _TCOS
    oTCOS = oTCOS_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    MR = M
    NR = _idiv(N + 1, 2)
    NRM1 = NR - 1
    if 2*NR != N:
        for J in range(1, NRM1 + 1):
            NRPJ = N + 1 - J
            for I in range(1, MR + 1):
                S = Q_[oQ+I+J*s1Q] - Q_[oQ+I+NRPJ*s1Q]
                T = Q_[oQ+I+J*s1Q] + Q_[oQ+I+NRPJ*s1Q]
                Q_[oQ+I+J*s1Q] = S
                Q_[oQ+I+NRPJ*s1Q] = T
        for I in range(1, MR + 1):
            Q_[oQ+I+NR*s1Q] = 2.0*Q_[oQ+I+NR*s1Q]
        LH = _idiv(NRM1, 2)
        for J in range(1, LH + 1):
            NRMJ = NR - J
            for I in range(1, MR + 1):
                S = Q_[oQ+I+J*s1Q]
                Q_[oQ+I+J*s1Q] = Q_[oQ+I+NRMJ*s1Q]
                Q_[oQ+I+NRMJ*s1Q] = S
        cmposd(([MR], 0), ([NRM1], 0), ([2], 0), _A, _BB, _C, _Q, _IDIMQ, _B, _W, _D, _TCOS, _P)
        IPSTOR = int(W_[oW+1].real)
        cmposn(([MR], 0), ([NR], 0), ([2], 0), ([1], 0), _A, _BB, _C, (Q_, oQ+NR*s1Q+1), _IDIMQ, _B, _B2, _B3, _W, _W2, _W3, _D, _TCOS, _P)
        IPSTOR = max(IPSTOR, int(W_[oW+1].real))
        for J in range(1, NRM1 + 1):
            NRPJ = NR + J
            for I in range(1, MR + 1):
                S = 0.5*(Q_[oQ+I+NRPJ*s1Q] + Q_[oQ+I+J*s1Q])
                T = 0.5*(Q_[oQ+I+NRPJ*s1Q] - Q_[oQ+I+J*s1Q])
                Q_[oQ+I+NRPJ*s1Q] = T
                Q_[oQ+I+J*s1Q] = S
        for I in range(1, MR + 1):
            Q_[oQ+I+NR*s1Q] = 0.5*Q_[oQ+I+NR*s1Q]
        for J in range(1, LH + 1):
            NRMJ = NR - J
            for I in range(1, MR + 1):
                S = Q_[oQ+I+J*s1Q]
                Q_[oQ+I+J*s1Q] = Q_[oQ+I+NRMJ*s1Q]
                Q_[oQ+I+NRMJ*s1Q] = S
        W_[oW+1] = complex(float(IPSTOR), 0.0)
        return
    for J in range(1, NRM1 + 1):
        NRMJ = NR - J
        NRPJ = NR + J
        for I in range(1, MR + 1):
            S = Q_[oQ+I+NRMJ*s1Q] - Q_[oQ+I+NRPJ*s1Q]
            T = Q_[oQ+I+NRMJ*s1Q] + Q_[oQ+I+NRPJ*s1Q]
            Q_[oQ+I+NRMJ*s1Q] = S
            Q_[oQ+I+NRPJ*s1Q] = T
    for I in range(1, MR + 1):
        Q_[oQ+I+NR*s1Q] = 2.0*Q_[oQ+I+NR*s1Q]
        Q_[oQ+I+N*s1Q] = 2.0*Q_[oQ+I+N*s1Q]
    cmposd(([MR], 0), ([NRM1], 0), ([1], 0), _A, _BB, _C, _Q, _IDIMQ, _B, _W, _D, _TCOS, _P)
    IPSTOR = int(W_[oW+1].real)
    cmposn(([MR], 0), ([NR + 1], 0), ([1], 0), ([1], 0), _A, _BB, _C, (Q_, oQ+NR*s1Q+1), _IDIMQ, _B, _B2, _B3, _W, _W2, _W3, _D, _TCOS, _P)
    IPSTOR = max(IPSTOR, int(W_[oW+1].real))
    for J in range(1, NRM1 + 1):
        NRMJ = NR - J
        NRPJ = NR + J
        for I in range(1, MR + 1):
            S = 0.5*(Q_[oQ+I+NRPJ*s1Q] + Q_[oQ+I+NRMJ*s1Q])
            T = 0.5*(Q_[oQ+I+NRPJ*s1Q] - Q_[oQ+I+NRMJ*s1Q])
            Q_[oQ+I+NRMJ*s1Q] = S
            Q_[oQ+I+NRPJ*s1Q] = T
    for I in range(1, MR + 1):
        Q_[oQ+I+NR*s1Q] = 0.5*Q_[oQ+I+NR*s1Q]
        Q_[oQ+I+N*s1Q] = 0.5*Q_[oQ+I+N*s1Q]
    W_[oW+1] = complex(float(IPSTOR), 0.0)
    return
