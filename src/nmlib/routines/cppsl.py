from .caxpy import caxpy
from .cdotc import cdotc

def cppsl(_AP, _N, _B):
    """Solve the complex Hermitian positive definite system using the factors computed by CPPCO or CPPFA."""
    N = _N[0][_N[1]]
    T = complex(0.0, 0.0)
    K = KB = KK = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    KK = 0
    _r1 = range(1, N + 1)
    for K in _r1:
        T = cdotc(([K - 1], 0), (AP_, oAP+KK+1), ([1], 0), (B_, oB+1), ([1], 0))
        KK = KK + K
        B_[oB+K] = (B_[oB+K] - T)/AP_[oAP+KK]
    else: K = _r1.start + len(_r1)*_r1.step
    for KB in range(1, N + 1):
        K = N + 1 - KB
        B_[oB+K] = B_[oB+K]/AP_[oAP+KK]
        KK = KK - K
        T = -B_[oB+K]
        caxpy(([K - 1], 0), ([T], 0), (AP_, oAP+KK+1), ([1], 0), (B_, oB+1), ([1], 0))
    return
