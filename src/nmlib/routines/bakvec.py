def bakvec(_NM, _N, _T, _E, _M, _Z, _IERR):
    """Form the eigenvectors of a certain real non-symmetric tridiagonal matrix from a symmetric tridiagonal matrix output from FIGI."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    IERR_, oIERR = _IERR
    I = J = 0
    T_, oT_ = _T
    s1T = NM
    oT = oT_ - s1T - 1
    E_, oE_ = _E
    oE = oE_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    IERR_[oIERR] = 0
    if M == 0:
        return
    E_[oE+1] = 1.0
    if N == 1:
        return
    for I in range(2, N + 1):
        if E_[oE+I] == 0.0:
            if T_[oT+I+s1T] != 0.0 or T_[oT+I+3*s1T-1] != 0.0:
                IERR_[oIERR] = 2*N + I
                return
            E_[oE+I] = 1.0
        else:
            E_[oE+I] = E_[oE+I-1]*E_[oE+I]/T_[oT+I+3*s1T-1]
    for J in range(1, M + 1):
        for I in range(2, N + 1):
            Z_[oZ+I+J*s1Z] = Z_[oZ+I+J*s1Z]*E_[oE+I]
    return
