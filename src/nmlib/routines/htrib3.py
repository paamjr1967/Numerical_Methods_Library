def htrib3(_NM, _N, _A, _TAU, _M, _ZR, _ZI):
    """Compute the eigenvectors of a complex Hermitian matrix from the eigenvectors of a real symmetric tridiagonal matrix output from HTRID3."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    I = J = K = L = 0
    H = S = SI = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    TAU_, oTAU_ = _TAU
    oTAU = oTAU_ - 3
    ZR_, oZR_ = _ZR
    s1ZR = NM
    oZR = oZR_ - s1ZR - 1
    ZI_, oZI_ = _ZI
    s1ZI = NM
    oZI = oZI_ - s1ZI - 1
    if M == 0:
        return
    for K in range(1, N + 1):
        for J in range(1, M + 1):
            ZI_[oZI+K+J*s1ZI] = -(ZR_[oZR+K+J*s1ZR]*TAU_[oTAU+K*2+2])
            ZR_[oZR+K+J*s1ZR] = ZR_[oZR+K+J*s1ZR]*TAU_[oTAU+K*2+1]
    if N == 1:
        return
    for I in range(2, N + 1):
        L = I - 1
        H = A_[oA+I+I*s1A]
        if H != 0.0:
            for J in range(1, M + 1):
                S = 0.0
                SI = 0.0
                for K in range(1, L + 1):
                    S = S + A_[oA+I+K*s1A]*ZR_[oZR+K+J*s1ZR] - A_[oA+K+I*s1A]*ZI_[oZI+K+J*s1ZI]
                    SI = SI + A_[oA+I+K*s1A]*ZI_[oZI+K+J*s1ZI] + A_[oA+K+I*s1A]*ZR_[oZR+K+J*s1ZR]
                S = S/H/H
                SI = SI/H/H
                for K in range(1, L + 1):
                    ZR_[oZR+K+J*s1ZR] = ZR_[oZR+K+J*s1ZR] - S*A_[oA+I+K*s1A] - SI*A_[oA+K+I*s1A]
                    ZI_[oZI+K+J*s1ZI] = ZI_[oZI+K+J*s1ZI] - SI*A_[oA+I+K*s1A] + S*A_[oA+K+I*s1A]
    return
