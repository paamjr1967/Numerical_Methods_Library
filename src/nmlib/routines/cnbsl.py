from .caxpy import caxpy
from .cdotc import cdotc

def cnbsl(_ABE, _LDA, _N, _ML, _MU, _IPVT, _B, _JOB):
    """Solve a complex band system using the factors computed by CNBCO or CNBFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    JOB = _JOB[0][_JOB[1]]
    T = complex(0.0, 0.0)
    K = KB = L = LB = LDB = LM = M = MLM = NM1 = 0
    ABE_, oABE_ = _ABE
    s1ABE = LDA
    oABE = oABE_ - s1ABE - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    M = MU + ML + 1
    NM1 = N - 1
    LDB = 1 - LDA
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
                        MLM = ML - (LM - 1)
                        caxpy(([LM], 0), ([T], 0), (ABE_, oABE+K + LM+MLM*s1ABE), ([LDB], 0), (B_, oB+K+1), ([1], 0))
                    else: K = _r2.start + len(_r2)*_r2.step
                _p1 = 30
            if _p1 == 30:
                for KB in range(1, N + 1):
                    K = N + 1 - KB
                    B_[oB+K] = B_[oB+K]/ABE_[oABE+K+(ML + 1)*s1ABE]
                    LM = min(K, M) - 1
                    LB = K - LM
                    T = -B_[oB+K]
                    caxpy(([LM], 0), ([T], 0), (ABE_, oABE+K+(ML + 2)*s1ABE-1), ([LDB], 0), (B_, oB+LB), ([1], 0))
                return
            break
    _r3 = range(1, N + 1)
    for K in _r3:
        LM = min(K, M) - 1
        LB = K - LM
        T = cdotc(([LM], 0), (ABE_, oABE+K+(ML + 2)*s1ABE-1), ([LDB], 0), (B_, oB+LB), ([1], 0))
        B_[oB+K] = (B_[oB+K] - T)/ABE_[oABE+K+(ML + 1)*s1ABE].conjugate()
    else: K = _r3.start + len(_r3)*_r3.step
    if ML == 0:
        return
    if NM1 < 1:
        return
    for KB in range(1, NM1 + 1):
        K = N - KB
        LM = min(ML, N - K)
        MLM = ML - (LM - 1)
        B_[oB+K] = B_[oB+K] + cdotc(([LM], 0), (ABE_, oABE+K + LM+MLM*s1ABE), ([LDB], 0), (B_, oB+K+1), ([1], 0))
        L = IPVT_[oIPVT+K]
        if L != K:
            T = B_[oB+L]
            B_[oB+L] = B_[oB+K]
            B_[oB+K] = T
    return
