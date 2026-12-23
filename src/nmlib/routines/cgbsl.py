from .caxpy import caxpy
from .cdotc import cdotc

def cgbsl(_ABD, _LDA, _N, _ML, _MU, _IPVT, _B, _JOB):
    """Solve the complex band system A*X=B or CTRANS(A)*X=B using the factors computed by CGBCO or CGBFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    JOB = _JOB[0][_JOB[1]]
    T = complex(0.0, 0.0)
    K = KB = L = LA = LB = LM = M = NM1 = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    M = MU + ML + 1
    NM1 = N - 1
    if JOB == 0:
        _p1 = 0
        while True:
            if _p1 == 0:
                if ML != 0:
                    if NM1 < 1:
                        _p1 = 30
                        continue
                    _r2 = range(1, NM1 + 1)
                    for K in _r2:
                        LM = min(ML, N - K)
                        L = IPVT_[oIPVT+K]
                        T = B_[oB+L]
                        if L != K:
                            B_[oB+L] = B_[oB+K]
                            B_[oB+K] = T
                        caxpy(([LM], 0), ([T], 0), (ABD_, oABD+M+K*s1ABD+1), ([1], 0), (B_, oB+K+1), ([1], 0))
                    else: K = _r2.start + len(_r2)*_r2.step
                _p1 = 30
            if _p1 == 30:
                for KB in range(1, N + 1):
                    K = N + 1 - KB
                    B_[oB+K] = B_[oB+K]/ABD_[oABD+M+K*s1ABD]
                    LM = min(K, M) - 1
                    LA = M - LM
                    LB = K - LM
                    T = -B_[oB+K]
                    caxpy(([LM], 0), ([T], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (B_, oB+LB), ([1], 0))
                return
            break
    _r3 = range(1, N + 1)
    for K in _r3:
        LM = min(K, M) - 1
        LA = M - LM
        LB = K - LM
        T = cdotc(([LM], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (B_, oB+LB), ([1], 0))
        B_[oB+K] = (B_[oB+K] - T)/ABD_[oABD+M+K*s1ABD].conjugate()
    else: K = _r3.start + len(_r3)*_r3.step
    if ML == 0:
        return
    if NM1 < 1:
        return
    for KB in range(1, NM1 + 1):
        K = N - KB
        LM = min(ML, N - K)
        B_[oB+K] = B_[oB+K] + cdotc(([LM], 0), (ABD_, oABD+M+K*s1ABD+1), ([1], 0), (B_, oB+K+1), ([1], 0))
        L = IPVT_[oIPVT+K]
        if L != K:
            T = B_[oB+L]
            B_[oB+L] = B_[oB+K]
            B_[oB+K] = T
    return
