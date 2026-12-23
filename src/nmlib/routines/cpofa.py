from .._rt import sqrt
from .cdotc import cdotc

def cpofa(_A, _LDA, _N, _INFO):
    """Factor a complex Hermitian positive definite matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    INFO_, oINFO = _INFO
    T = complex(0.0, 0.0)
    S = 0.0
    J = JM1 = K = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    for J in range(1, N + 1):
        INFO_[oINFO] = J
        S = 0.0
        JM1 = J - 1
        if not JM1 < 1:
            for K in range(1, JM1 + 1):
                T = A_[oA+K+J*s1A] - cdotc(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
                T = T/A_[oA+K+K*s1A]
                A_[oA+K+J*s1A] = T
                S = S + (T*T.conjugate()).real
        S = A_[oA+J+J*s1A].real - S
        if S <= 0.0 or A_[oA+J+J*s1A].imag != 0.0:
            return
        A_[oA+J+J*s1A] = complex(sqrt(S), 0.0)
    INFO_[oINFO] = 0
    return
