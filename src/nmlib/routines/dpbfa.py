from .._rt import sqrt
from .ddot import ddot

def dpbfa(_ABD, _LDA, _N, _M, _INFO):
    """Factor a real symmetric positive definite matrix stored in in band form."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    INFO_, oINFO = _INFO
    T = S = 0.0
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
                T = ABD_[oABD+K+J*s1ABD] - ddot(([K - MU], 0), (ABD_, oABD+IK+JK*s1ABD), ([1], 0), (ABD_, oABD+MU+J*s1ABD), ([1], 0))
                T = T/ABD_[oABD+M+JK*s1ABD+1]
                ABD_[oABD+K+J*s1ABD] = T
                S = S + T*T
                IK = IK - 1
                JK = JK + 1
        S = ABD_[oABD+M+J*s1ABD+1] - S
        if S <= 0.0:
            return
        ABD_[oABD+M+J*s1ABD+1] = sqrt(S)
    INFO_[oINFO] = 0
    return
