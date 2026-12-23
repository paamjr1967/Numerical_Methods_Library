from .._rt import _pow, exp

NG = 5
ALPH1 = 1.0
ALPH2 = 1.0

def dedit2(_Y, _T, _ERM):
    """Subsidiary to DDASQC."""
    T = _T[0][_T[1]]
    ERM_, oERM = _ERM
    I = J = K = 0
    A1 = A2 = ER = EX = YT = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    ERM_[oERM] = 0.0
    if T == 0.0:
        return
    EX = 0.0
    if T <= 30.0:
        EX = exp(-(2.0*T))
    A2 = 1.0
    for J in range(1, NG + 1):
        A1 = 1.0
        for I in range(1, NG + 1):
            K = I + (J - 1)*NG
            YT = _pow(T, I + J - 2)*EX*A1*A2
            ER = abs(Y_[oY+K] - YT)
            ERM_[oERM] = max(ERM_[oERM], ER)
            A1 = A1*ALPH1/I
        A2 = A2*ALPH2/J
    return
