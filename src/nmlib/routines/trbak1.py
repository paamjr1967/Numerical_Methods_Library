def trbak1(_NM, _N, _A, _E, _M, _Z):
    """Form the eigenvectors of real symmetric matrix from the eigenvectors of a symmetric tridiagonal matrix formed by TRED1."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    I = J = K = L = 0
    S = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    E_, oE_ = _E
    oE = oE_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if M == 0:
        return
    if N == 1:
        return
    for I in range(2, N + 1):
        L = I - 1
        if E_[oE+I] != 0.0:
            for J in range(1, M + 1):
                S = 0.0
                for K in range(1, L + 1):
                    S = S + A_[oA+I+K*s1A]*Z_[oZ+K+J*s1Z]
                S = S/A_[oA+I+L*s1A]/E_[oE+I]
                for K in range(1, L + 1):
                    Z_[oZ+K+J*s1Z] = Z_[oZ+K+J*s1Z] + S*A_[oA+I+K*s1A]
    return
