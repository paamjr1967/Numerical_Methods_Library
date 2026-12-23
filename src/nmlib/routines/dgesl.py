from .daxpy import daxpy
from .ddot import ddot

def dgesl(_A, _LDA, _N, _IPVT, _B, _JOB):
    """Solve the real system A*X=B or TRANS(A)*X=B using the factors computed by DGECO or DGEFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    T = 0.0
    K = KB = L = NM1 = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    NM1 = N - 1
    if JOB == 0:
        if not NM1 < 1:
            _r1 = range(1, NM1 + 1)
            for K in _r1:
                L = IPVT_[oIPVT+K]
                T = B_[oB+L]
                if L != K:
                    B_[oB+L] = B_[oB+K]
                    B_[oB+K] = T
                daxpy(([N - K], 0), ([T], 0), (A_, oA+K+K*s1A+1), ([1], 0), (B_, oB+K+1), ([1], 0))
            else: K = _r1.start + len(_r1)*_r1.step
        for KB in range(1, N + 1):
            K = N + 1 - KB
            B_[oB+K] = B_[oB+K]/A_[oA+K+K*s1A]
            T = -B_[oB+K]
            daxpy(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
        return
    _r2 = range(1, N + 1)
    for K in _r2:
        T = ddot(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
        B_[oB+K] = (B_[oB+K] - T)/A_[oA+K+K*s1A]
    else: K = _r2.start + len(_r2)*_r2.step
    if NM1 < 1:
        return
    for KB in range(1, NM1 + 1):
        K = N - KB
        B_[oB+K] = B_[oB+K] + ddot(([N - K], 0), (A_, oA+K+K*s1A+1), ([1], 0), (B_, oB+K+1), ([1], 0))
        L = IPVT_[oIPVT+K]
        if L != K:
            T = B_[oB+L]
            B_[oB+L] = B_[oB+K]
            B_[oB+K] = T
    return
