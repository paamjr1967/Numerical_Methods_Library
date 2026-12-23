from .caxpy import caxpy
from .cdotc import cdotc

def cpbsl(_ABD, _LDA, _N, _M, _B):
    """Solve the complex Hermitian positive definite band system using the factors computed by CPBCO or CPBFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    T = complex(0.0, 0.0)
    K = KB = LA = LB = LM = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    B_, oB_ = _B
    oB = oB_ - 1
    _r1 = range(1, N + 1)
    for K in _r1:
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        T = cdotc(([LM], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (B_, oB+LB), ([1], 0))
        B_[oB+K] = (B_[oB+K] - T)/ABD_[oABD+M+K*s1ABD+1]
    else: K = _r1.start + len(_r1)*_r1.step
    for KB in range(1, N + 1):
        K = N + 1 - KB
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        B_[oB+K] = B_[oB+K]/ABD_[oABD+M+K*s1ABD+1]
        T = -B_[oB+K]
        caxpy(([LM], 0), ([T], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (B_, oB+LB), ([1], 0))
    return
