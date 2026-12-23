from .._rt import _idiv, _imod
from .caxpy import caxpy
from .cscal import cscal

def cpodi(_A, _LDA, _N, _DET, _JOB):
    """Compute the determinant and inverse of a certain complex Hermitian positive definite matrix using the factors computed by CPOCO, CPOFA, or CQRDC."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    T = complex(0.0, 0.0)
    S = 0.0
    I = J = JM1 = K = KP1 = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    DET_, oDET_ = _DET
    oDET = oDET_ - 1
    _j = 0
    if _idiv(JOB, 10) != 0:
        _p1 = 0
        while True:
            if _p1 == 0:
                DET_[oDET+1] = 1.0
                DET_[oDET+2] = 0.0
                S = 10.0
                for I in range(1, N + 1):
                    DET_[oDET+1] = A_[oA+I+I*s1A].real**2*DET_[oDET+1]
                    if DET_[oDET+1] == 0.0:
                        _p1 = 60
                        _j = 60
                        break
                    while True:
                        if not DET_[oDET+1] >= 1.0:
                            DET_[oDET+1] = S*DET_[oDET+1]
                            DET_[oDET+2] = DET_[oDET+2] - 1.0
                            continue
                        break
                    while True:
                        if not DET_[oDET+1] < S:
                            DET_[oDET+1] = DET_[oDET+1]/S
                            DET_[oDET+2] = DET_[oDET+2] + 1.0
                            continue
                        break
                if _j:
                    _j = 0; continue
                _p1 = 60
            if _p1 == 60:
                pass
            break
    if _imod(JOB, 10) == 0:
        return
    for K in range(1, N + 1):
        A_[oA+K+K*s1A] = complex(1.0, 0.0)/A_[oA+K+K*s1A]
        T = -A_[oA+K+K*s1A]
        cscal(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0))
        KP1 = K + 1
        if not N < KP1:
            for J in range(KP1, N + 1):
                T = A_[oA+K+J*s1A]
                A_[oA+K+J*s1A] = complex(0.0, 0.0)
                caxpy(([K], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
    for J in range(1, N + 1):
        JM1 = J - 1
        if not JM1 < 1:
            for K in range(1, JM1 + 1):
                T = A_[oA+K+J*s1A].conjugate()
                caxpy(([K], 0), ([T], 0), (A_, oA+J*s1A+1), ([1], 0), (A_, oA+K*s1A+1), ([1], 0))
        T = A_[oA+J+J*s1A].conjugate()
        cscal(([J], 0), ([T], 0), (A_, oA+J*s1A+1), ([1], 0))
    return
