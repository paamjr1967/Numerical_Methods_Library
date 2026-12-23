def rebak(_NM, _N, _B, _DL, _M, _Z):
    """Form the eigenvectors of a generalized symmetric eigensystem from the eigenvectors of derived matrix output from REDUC or REDUC2."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    I = J = K = I1 = II = 0
    X = 0.0
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    DL_, oDL_ = _DL
    oDL = oDL_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if M == 0:
        return
    for J in range(1, M + 1):
        for II in range(1, N + 1):
            I = N + 1 - II
            I1 = I + 1
            X = Z_[oZ+I+J*s1Z]
            if I != N:
                for K in range(I1, N + 1):
                    X = X - B_[oB+K+I*s1B]*Z_[oZ+K+J*s1Z]
            Z_[oZ+I+J*s1Z] = X/DL_[oDL+I]
    return
