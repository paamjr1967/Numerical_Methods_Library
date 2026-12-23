from .daxpy import daxpy
from .dscal import dscal
from .idamax import idamax

def dgefa(_A, _LDA, _N, _IPVT, _INFO):
    """Factor a matrix using Gaussian elimination."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    INFO_, oINFO = _INFO
    T = 0.0
    J = K = KP1 = L = NM1 = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    INFO_[oINFO] = 0
    NM1 = N - 1
    if not NM1 < 1:
        for K in range(1, NM1 + 1):
            KP1 = K + 1
            L = idamax(([N - K + 1], 0), (A_, oA+K+K*s1A), ([1], 0)) + K - 1
            IPVT_[oIPVT+K] = L
            if A_[oA+L+K*s1A] != 0.0:
                if L != K:
                    T = A_[oA+L+K*s1A]
                    A_[oA+L+K*s1A] = A_[oA+K+K*s1A]
                    A_[oA+K+K*s1A] = T
                T = -(1.0/A_[oA+K+K*s1A])
                dscal(([N - K], 0), ([T], 0), (A_, oA+K+K*s1A+1), ([1], 0))
                for J in range(KP1, N + 1):
                    T = A_[oA+L+J*s1A]
                    if L != K:
                        A_[oA+L+J*s1A] = A_[oA+K+J*s1A]
                        A_[oA+K+J*s1A] = T
                    daxpy(([N - K], 0), ([T], 0), (A_, oA+K+K*s1A+1), ([1], 0), (A_, oA+K+J*s1A+1), ([1], 0))
            else:
                INFO_[oINFO] = K
    IPVT_[oIPVT+N] = N
    if A_[oA+N+N*s1A] == 0.0:
        INFO_[oINFO] = N
    return
