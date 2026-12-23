from .caxpy import caxpy
from .cdotc import cdotc

def cposl(_A, _LDA, _N, _B):
    """Solve the complex Hermitian positive definite linear system using the factors computed by CPOCO or CPOFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    T = complex(0.0, 0.0)
    K = KB = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    oB = oB_ - 1
    _r1 = range(1, N + 1)
    for K in _r1:
        T = cdotc(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
        B_[oB+K] = (B_[oB+K] - T)/A_[oA+K+K*s1A]
    else: K = _r1.start + len(_r1)*_r1.step
    for KB in range(1, N + 1):
        K = N + 1 - KB
        B_[oB+K] = B_[oB+K]/A_[oA+K+K*s1A]
        T = -B_[oB+K]
        caxpy(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
    return
