from .caxpy import caxpy
from .cscal import cscal
from .cswap import cswap
from .icamax import icamax

def cnbfa(_ABE, _LDA, _N, _ML, _MU, _IPVT, _INFO):
    """Factor a band matrix by elimination."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    INFO_, oINFO = _INFO
    ML1 = MB = M = N1 = LDB = I = J = K = L = LM = LM1 = LM2 = 0
    MP = 0
    T = ZDUM = complex(0.0, 0.0)
    ABE_, oABE_ = _ABE
    s1ABE = LDA
    oABE = oABE_ - s1ABE - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    ML1 = ML + 1
    MB = ML + MU
    M = ML + MU + 1
    N1 = N - 1
    LDB = LDA - 1
    INFO_[oINFO] = 0
    if not N <= 1:
        if not ML <= 0:
            for J in range(1, ML + 1):
                for I in range(1, N + 1):
                    ABE_[oABE+I+(M + J)*s1ABE] = complex(0.0, 0.0)
        for K in range(1, N1 + 1):
            LM = min(N - K, ML)
            LM1 = LM + 1
            LM2 = ML1 - LM
            L = -icamax(([LM1], 0), (ABE_, oABE+LM + K+LM2*s1ABE), ([LDB], 0)) + LM1 + K
            IPVT_[oIPVT+K] = L
            MP = min(MB, N - K)
            if L != K:
                cswap(([MP + 1], 0), (ABE_, oABE+K+ML1*s1ABE), _LDA, (ABE_, oABE+L+(ML1 + K - L)*s1ABE), _LDA)
            if CABS1(ABE_[oABE+K+ML1*s1ABE]) != 0.0:
                T = -(complex(1.0, 0.0)/ABE_[oABE+K+ML1*s1ABE])
                cscal(([LM], 0), ([T], 0), (ABE_, oABE+LM + K+LM2*s1ABE), ([LDB], 0))
                for J in range(1, MP + 1):
                    caxpy(([LM], 0), (ABE_, oABE+K+(ML1 + J)*s1ABE), (ABE_, oABE+LM + K+LM2*s1ABE), ([LDB], 0), (ABE_, oABE+LM + K+(LM2 + J)*s1ABE), ([LDB], 0))
            else:
                INFO_[oINFO] = K
    IPVT_[oIPVT+N] = N
    if CABS1(ABE_[oABE+N+ML1*s1ABE]) == 0.0:
        INFO_[oINFO] = N
    return
