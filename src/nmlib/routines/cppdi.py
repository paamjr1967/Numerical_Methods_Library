from .._rt import _idiv, _imod
from .caxpy import caxpy
from .cscal import cscal

def cppdi(_AP, _N, _DET, _JOB):
    """Compute the determinant and inverse of a complex Hermitian positive definite matrix using factors from CPPCO or CPPFA."""
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    T = complex(0.0, 0.0)
    S = 0.0
    I = II = J = JJ = JM1 = J1 = K = KJ = KK = KP1 = K1 = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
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
                II = 0
                for I in range(1, N + 1):
                    II = II + I
                    DET_[oDET+1] = AP_[oAP+II].real**2*DET_[oDET+1]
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
    KK = 0
    for K in range(1, N + 1):
        K1 = KK + 1
        KK = KK + K
        AP_[oAP+KK] = complex(1.0, 0.0)/AP_[oAP+KK]
        T = -AP_[oAP+KK]
        cscal(([K - 1], 0), ([T], 0), (AP_, oAP+K1), ([1], 0))
        KP1 = K + 1
        J1 = KK + 1
        KJ = KK + K
        if not N < KP1:
            for J in range(KP1, N + 1):
                T = AP_[oAP+KJ]
                AP_[oAP+KJ] = complex(0.0, 0.0)
                caxpy(([K], 0), ([T], 0), (AP_, oAP+K1), ([1], 0), (AP_, oAP+J1), ([1], 0))
                J1 = J1 + J
                KJ = KJ + J
    JJ = 0
    for J in range(1, N + 1):
        J1 = JJ + 1
        JJ = JJ + J
        JM1 = J - 1
        K1 = 1
        KJ = J1
        if not JM1 < 1:
            for K in range(1, JM1 + 1):
                T = AP_[oAP+KJ].conjugate()
                caxpy(([K], 0), ([T], 0), (AP_, oAP+J1), ([1], 0), (AP_, oAP+K1), ([1], 0))
                K1 = K1 + K
                KJ = KJ + 1
        T = AP_[oAP+JJ].conjugate()
        cscal(([J], 0), ([T], 0), (AP_, oAP+J1), ([1], 0))
    return
