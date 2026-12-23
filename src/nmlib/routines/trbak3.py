from .._rt import _idiv

def trbak3(_NM, _N, _NV, _A, _M, _Z):
    """Form the eigenvectors of a real symmetric matrix from the eigenvectors of a symmetric tridiagonal matrix formed by TRED3."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    NV = _NV[0][_NV[1]]
    M = _M[0][_M[1]]
    I = J = K = L = IK = IZ = 0
    H = S = 0.0
    A_, oA_ = _A
    oA = oA_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if M == 0:
        return
    if N == 1:
        return
    for I in range(2, N + 1):
        L = I - 1
        IZ = _idiv(I*L, 2)
        IK = IZ + I
        H = A_[oA+IK]
        if H != 0.0:
            for J in range(1, M + 1):
                S = 0.0
                IK = IZ
                for K in range(1, L + 1):
                    IK = IK + 1
                    S = S + A_[oA+IK]*Z_[oZ+K+J*s1Z]
                S = S/H/H
                IK = IZ
                for K in range(1, L + 1):
                    IK = IK + 1
                    Z_[oZ+K+J*s1Z] = Z_[oZ+K+J*s1Z] - S*A_[oA+IK]
    return
