from .._rt import sqrt
from .cdotc import cdotc

def cpbfa(_ABD, _LDA, _N, _M, _INFO):
    """Factor a complex Hermitian positive definite matrix stored in band form."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    INFO_, oINFO = _INFO
    T = complex(0.0, 0.0)
    S = 0.0
    IK = J = JK = K = MU = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    for J in range(1, N + 1):
        INFO_[oINFO] = J
        S = 0.0
        IK = M + 1
        JK = max(J - M, 1)
        MU = max(M + 2 - J, 1)
        if not M < MU:
            for K in range(MU, M + 1):
                T = ABD_[oABD+K+J*s1ABD] - cdotc(([K - MU], 0), (ABD_, oABD+IK+JK*s1ABD), ([1], 0), (ABD_, oABD+MU+J*s1ABD), ([1], 0))
                T = T/ABD_[oABD+M+JK*s1ABD+1]
                ABD_[oABD+K+J*s1ABD] = T
                S = S + (T*T.conjugate()).real
                IK = IK - 1
                JK = JK + 1
        S = ABD_[oABD+M+J*s1ABD+1].real - S
        if S <= 0.0 or ABD_[oABD+M+J*s1ABD+1].imag != 0.0:
            return
        ABD_[oABD+M+J*s1ABD+1] = complex(sqrt(S), 0.0)
    INFO_[oINFO] = 0
    return
