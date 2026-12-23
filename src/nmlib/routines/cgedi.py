from .._rt import _idiv, _imod
from .caxpy import caxpy
from .cscal import cscal
from .cswap import cswap

def cgedi(_A, _LDA, _N, _IPVT, _DET, _WORK, _JOB):
    """Compute the determinant and inverse of a matrix using the factors computed by CGECO or CGEFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    T = ZDUM = complex(0.0, 0.0)
    TEN = 0.0
    I = J = K = KB = KP1 = L = NM1 = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    DET_, oDET_ = _DET
    oDET = oDET_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    _j = 0
    if _idiv(JOB, 10) != 0:
        _p1 = 0
        while True:
            if _p1 == 0:
                DET_[oDET+1] = complex(1.0, 0.0)
                DET_[oDET+2] = complex(0.0, 0.0)
                TEN = 10.0
                for I in range(1, N + 1):
                    if IPVT_[oIPVT+I] != I:
                        DET_[oDET+1] = -DET_[oDET+1]
                    DET_[oDET+1] = A_[oA+I+I*s1A]*DET_[oDET+1]
                    if CABS1(DET_[oDET+1]) == 0.0:
                        _p1 = 60
                        _j = 60
                        break
                    while True:
                        if not CABS1(DET_[oDET+1]) >= 1.0:
                            DET_[oDET+1] = complex(TEN, 0.0)*DET_[oDET+1]
                            DET_[oDET+2] = DET_[oDET+2] - complex(1.0, 0.0)
                            continue
                        break
                    while True:
                        if not CABS1(DET_[oDET+1]) < TEN:
                            DET_[oDET+1] = DET_[oDET+1]/complex(TEN, 0.0)
                            DET_[oDET+2] = DET_[oDET+2] + complex(1.0, 0.0)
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
    _r2 = range(1, N + 1)
    for K in _r2:
        A_[oA+K+K*s1A] = complex(1.0, 0.0)/A_[oA+K+K*s1A]
        T = -A_[oA+K+K*s1A]
        cscal(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0))
        KP1 = K + 1
        if not N < KP1:
            for J in range(KP1, N + 1):
                T = A_[oA+K+J*s1A]
                A_[oA+K+J*s1A] = complex(0.0, 0.0)
                caxpy(([K], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
    else: K = _r2.start + len(_r2)*_r2.step
    NM1 = N - 1
    if NM1 < 1:
        return
    for KB in range(1, NM1 + 1):
        K = N - KB
        KP1 = K + 1
        for I in range(KP1, N + 1):
            WORK_[oWORK+I] = A_[oA+I+K*s1A]
            A_[oA+I+K*s1A] = complex(0.0, 0.0)
        for J in range(KP1, N + 1):
            T = WORK_[oWORK+J]
            caxpy(_N, ([T], 0), (A_, oA+J*s1A+1), ([1], 0), (A_, oA+K*s1A+1), ([1], 0))
        L = IPVT_[oIPVT+K]
        if L != K:
            cswap(_N, (A_, oA+K*s1A+1), ([1], 0), (A_, oA+L*s1A+1), ([1], 0))
    return
