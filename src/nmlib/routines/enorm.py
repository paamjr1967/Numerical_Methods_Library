from .._rt import sqrt

ONE = 1.0
RDWARF = 3.834e-20
RGIANT = 1.304e+19
ZERO = 0.0

def enorm(_N, _X):
    """Subsidiary to SNLS1, SNLS1E, SNSQ and SNSQE"""
    ENORM = 0.0
    N = _N[0][_N[1]]
    I = 0
    AGIANT = FLOATN = S1 = S2 = S3 = XABS = X1MAX = X3MAX = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    S1 = ZERO
    S2 = ZERO
    S3 = ZERO
    X1MAX = ZERO
    X3MAX = ZERO
    FLOATN = float(N)
    AGIANT = RGIANT/FLOATN
    for I in range(1, N + 1):
        XABS = abs(X_[oX+I])
        if not (XABS > RDWARF and XABS < AGIANT):
            if not XABS <= RDWARF:
                if not XABS <= X1MAX:
                    S1 = ONE + S1*(X1MAX/XABS)**2
                    X1MAX = XABS
                else:
                    S1 = S1 + (XABS/X1MAX)**2
            else:
                if not XABS <= X3MAX:
                    S3 = ONE + S3*(X3MAX/XABS)**2
                    X3MAX = XABS
                else:
                    if XABS != ZERO:
                        S3 = S3 + (XABS/X3MAX)**2
        else:
            S2 = S2 + XABS*XABS
    if S1 == ZERO:
        if S2 == ZERO:
            ENORM = X3MAX*sqrt(S3)
            return ENORM
        if S2 >= X3MAX:
            ENORM = sqrt(S2*(ONE + X3MAX/S2*(X3MAX*S3)))
        if S2 < X3MAX:
            ENORM = sqrt(X3MAX*(S2/X3MAX + X3MAX*S3))
        return ENORM
    ENORM = X1MAX*sqrt(S1 + S2/X1MAX/X1MAX)
    return ENORM
