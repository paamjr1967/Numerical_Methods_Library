from .caxpy import caxpy
from .cscal import cscal
from .icamax import icamax

def cgbfa(_ABD, _LDA, _N, _ML, _MU, _IPVT, _INFO):
    """Factor a band matrix using Gaussian elimination."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    INFO_, oINFO = _INFO
    T = ZDUM = complex(0.0, 0.0)
    I = I0 = J = JU = JZ = J0 = J1 = K = KP1 = L = LM = M = 0
    MM = NM1 = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    M = ML + MU + 1
    INFO_[oINFO] = 0
    J0 = MU + 2
    J1 = min(N, M) - 1
    if not J1 < J0:
        _r1 = range(J0, J1 + 1)
        for JZ in _r1:
            I0 = M + 1 - JZ
            for I in range(I0, ML + 1):
                ABD_[oABD+I+JZ*s1ABD] = complex(0.0, 0.0)
        else: JZ = _r1.start + len(_r1)*_r1.step
    JZ = J1
    JU = 0
    NM1 = N - 1
    if not NM1 < 1:
        for K in range(1, NM1 + 1):
            _p2 = 0
            while True:
                if _p2 == 0:
                    KP1 = K + 1
                    JZ = JZ + 1
                    if not JZ > N:
                        if ML < 1:
                            _p2 = 50
                            continue
                        for I in range(1, ML + 1):
                            ABD_[oABD+I+JZ*s1ABD] = complex(0.0, 0.0)
                    _p2 = 50
                if _p2 == 50:
                    LM = min(ML, N - K)
                    L = icamax(([LM + 1], 0), (ABD_, oABD+M+K*s1ABD), ([1], 0)) + M - 1
                    IPVT_[oIPVT+K] = L + K - M
                    if CABS1(ABD_[oABD+L+K*s1ABD]) != 0.0:
                        if L != M:
                            T = ABD_[oABD+L+K*s1ABD]
                            ABD_[oABD+L+K*s1ABD] = ABD_[oABD+M+K*s1ABD]
                            ABD_[oABD+M+K*s1ABD] = T
                        T = -(complex(1.0, 0.0)/ABD_[oABD+M+K*s1ABD])
                        cscal(([LM], 0), ([T], 0), (ABD_, oABD+M+K*s1ABD+1), ([1], 0))
                        JU = min(max(JU, MU + IPVT_[oIPVT+K]), N)
                        MM = M
                        if not JU < KP1:
                            for J in range(KP1, JU + 1):
                                L = L - 1
                                MM = MM - 1
                                T = ABD_[oABD+L+J*s1ABD]
                                if L != MM:
                                    ABD_[oABD+L+J*s1ABD] = ABD_[oABD+MM+J*s1ABD]
                                    ABD_[oABD+MM+J*s1ABD] = T
                                caxpy(([LM], 0), ([T], 0), (ABD_, oABD+M+K*s1ABD+1), ([1], 0), (ABD_, oABD+MM+J*s1ABD+1), ([1], 0))
                    else:
                        INFO_[oINFO] = K
                break
    IPVT_[oIPVT+N] = N
    if CABS1(ABD_[oABD+M+N*s1ABD]) == 0.0:
        INFO_[oINFO] = N
    return
