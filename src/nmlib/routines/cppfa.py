from .._rt import sqrt
from .cdotc import cdotc

def cppfa(_AP, _N, _INFO):
    """Factor a complex Hermitian positive definite matrix stored in packed form."""
    N = _N[0][_N[1]]
    INFO_, oINFO = _INFO
    T = complex(0.0, 0.0)
    S = 0.0
    J = JJ = JM1 = K = KJ = KK = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    JJ = 0
    for J in range(1, N + 1):
        INFO_[oINFO] = J
        S = 0.0
        JM1 = J - 1
        KJ = JJ
        KK = 0
        if not JM1 < 1:
            for K in range(1, JM1 + 1):
                KJ = KJ + 1
                T = AP_[oAP+KJ] - cdotc(([K - 1], 0), (AP_, oAP+KK+1), ([1], 0), (AP_, oAP+JJ+1), ([1], 0))
                KK = KK + K
                T = T/AP_[oAP+KK]
                AP_[oAP+KJ] = T
                S = S + (T*T.conjugate()).real
        JJ = JJ + J
        S = AP_[oAP+JJ].real - S
        if S <= 0.0 or AP_[oAP+JJ].imag != 0.0:
            return
        AP_[oAP+JJ] = complex(sqrt(S), 0.0)
    INFO_[oINFO] = 0
    return
