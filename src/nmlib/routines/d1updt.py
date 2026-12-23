from .._rt import _idiv, sqrt
from .d1mach import d1mach

ONE = 1.0
P25 = 0.25
P5 = 0.5
ZERO = 0.0

def d1updt(_M, _N, _S, _LS, _U, _V, _W, _SING):
    """Subsidiary to DNSQ and DNSQE"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LS = _LS[0][_LS[1]]
    SING_, oSING = _SING
    I = J = JJ = L = NM1 = NMJ = 0
    COS = COTAN = GIANT = SIN = TAN = TAU = TEMP = 0.0
    S_, oS_ = _S
    oS = oS_ - 1
    U_, oU_ = _U
    oU = oU_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    GIANT = d1mach(([2], 0))
    JJ = _idiv(N*(2*M - N + 1), 2) - (M - N)
    L = JJ
    for I in range(N, M + 1):
        W_[oW+I] = S_[oS+L]
        L = L + 1
    NM1 = N - 1
    if not NM1 < 1:
        for NMJ in range(1, NM1 + 1):
            J = N - NMJ
            JJ = JJ - (M - J + 1)
            W_[oW+J] = ZERO
            if V_[oV+J] != ZERO:
                if not abs(V_[oV+N]) >= abs(V_[oV+J]):
                    COTAN = V_[oV+N]/V_[oV+J]
                    SIN = P5/sqrt(P25 + P25*(COTAN*COTAN))
                    COS = SIN*COTAN
                    TAU = ONE
                    if abs(COS)*GIANT > ONE:
                        TAU = ONE/COS
                else:
                    TAN = V_[oV+J]/V_[oV+N]
                    COS = P5/sqrt(P25 + P25*(TAN*TAN))
                    SIN = COS*TAN
                    TAU = SIN
                V_[oV+N] = SIN*V_[oV+J] + COS*V_[oV+N]
                V_[oV+J] = TAU
                L = JJ
                for I in range(J, M + 1):
                    TEMP = COS*S_[oS+L] - SIN*W_[oW+I]
                    W_[oW+I] = SIN*S_[oS+L] + COS*W_[oW+I]
                    S_[oS+L] = TEMP
                    L = L + 1
    for I in range(1, M + 1):
        W_[oW+I] = W_[oW+I] + V_[oV+N]*U_[oU+I]
    SING_[oSING] = False
    if not NM1 < 1:
        _r1 = range(1, NM1 + 1)
        for J in _r1:
            if W_[oW+J] != ZERO:
                if not abs(S_[oS+JJ]) >= abs(W_[oW+J]):
                    COTAN = S_[oS+JJ]/W_[oW+J]
                    SIN = P5/sqrt(P25 + P25*(COTAN*COTAN))
                    COS = SIN*COTAN
                    TAU = ONE
                    if abs(COS)*GIANT > ONE:
                        TAU = ONE/COS
                else:
                    TAN = W_[oW+J]/S_[oS+JJ]
                    COS = P5/sqrt(P25 + P25*(TAN*TAN))
                    SIN = COS*TAN
                    TAU = SIN
                L = JJ
                for I in range(J, M + 1):
                    TEMP = COS*S_[oS+L] + SIN*W_[oW+I]
                    W_[oW+I] = -(SIN*S_[oS+L]) + COS*W_[oW+I]
                    S_[oS+L] = TEMP
                    L = L + 1
                W_[oW+J] = TAU
            if S_[oS+JJ] == ZERO:
                SING_[oSING] = True
            JJ = JJ + (M - J + 1)
        else: J = _r1.start + len(_r1)*_r1.step
    L = JJ
    for I in range(N, M + 1):
        S_[oS+L] = W_[oW+I]
        L = L + 1
    if S_[oS+JJ] == ZERO:
        SING_[oSING] = True
    return
