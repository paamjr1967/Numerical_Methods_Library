from .._rt import sqrt

def reduc(_NM, _N, _A, _B, _DL, _IERR):
    """Reduce a generalized symmetric eigenproblem to a standard symmetric eigenproblem using Cholesky factorization."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = J = K = I1 = J1 = NN = 0
    X = Y = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    DL_, oDL_ = _DL
    oDL = oDL_ - 1
    IERR_[oIERR] = 0
    NN = abs(N)
    if not N < 0:
        for I in range(1, N + 1):
            I1 = I - 1
            for J in range(I, N + 1):
                X = B_[oB+I+J*s1B]
                if I != 1:
                    for K in range(1, I1 + 1):
                        X = X - B_[oB+I+K*s1B]*B_[oB+J+K*s1B]
                if J == I:
                    if X <= 0.0:
                        IERR_[oIERR] = 7*N + 1
                        return
                    Y = sqrt(X)
                    DL_[oDL+I] = Y
                else:
                    B_[oB+J+I*s1B] = X/Y
    for I in range(1, NN + 1):
        I1 = I - 1
        Y = DL_[oDL+I]
        for J in range(I, NN + 1):
            X = A_[oA+I+J*s1A]
            if I != 1:
                for K in range(1, I1 + 1):
                    X = X - B_[oB+I+K*s1B]*A_[oA+J+K*s1A]
            A_[oA+J+I*s1A] = X/Y
    for J in range(1, NN + 1):
        J1 = J - 1
        for I in range(J, NN + 1):
            X = A_[oA+I+J*s1A]
            if I != J:
                I1 = I - 1
                for K in range(J, I1 + 1):
                    X = X - A_[oA+K+J*s1A]*B_[oB+I+K*s1B]
            if J != 1:
                for K in range(1, J1 + 1):
                    X = X - A_[oA+J+K*s1A]*B_[oB+I+K*s1B]
            A_[oA+I+J*s1A] = X/DL_[oDL+I]
    return
