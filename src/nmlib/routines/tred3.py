from .._rt import _idiv, _sign, sqrt

def tred3(_N, _NV, _A, _D, _E, _E2):
    """Reduce a real symmetric matrix stored in packed form to symmetric tridiagonal matrix using orthogonal transformations."""
    N = _N[0][_N[1]]
    NV = _NV[0][_NV[1]]
    I = J = K = L = II = IZ = JK = 0
    F = G = H = HH = SCALE = 0.0
    A_, oA_ = _A
    oA = oA_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    for II in range(1, N + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                I = N + 1 - II
                L = I - 1
                IZ = _idiv(I*L, 2)
                H = 0.0
                SCALE = 0.0
                if not L < 1:
                    for K in range(1, L + 1):
                        IZ = IZ + 1
                        D_[oD+K] = A_[oA+IZ]
                        SCALE = SCALE + abs(D_[oD+K])
                    if SCALE != 0.0:
                        _p1 = 140
                        continue
                E_[oE+I] = 0.0
                E2_[oE2+I] = 0.0
                _p1 = 290
                continue
            if _p1 == 140:
                for K in range(1, L + 1):
                    D_[oD+K] = D_[oD+K]/SCALE
                    H = H + D_[oD+K]*D_[oD+K]
                E2_[oE2+I] = SCALE*SCALE*H
                F = D_[oD+L]
                G = -_sign(sqrt(H), F)
                E_[oE+I] = SCALE*G
                H = H - F*G
                D_[oD+L] = F - G
                A_[oA+IZ] = SCALE*D_[oD+L]
                if L != 1:
                    F = 0.0
                    for J in range(1, L + 1):
                        G = 0.0
                        JK = _idiv(J*(J - 1), 2)
                        for K in range(1, L + 1):
                            JK = JK + 1
                            if K > J:
                                JK = JK + K - 2
                            G = G + A_[oA+JK]*D_[oD+K]
                        E_[oE+J] = G/H
                        F = F + E_[oE+J]*D_[oD+J]
                    HH = F/(H + H)
                    JK = 0
                    for J in range(1, L + 1):
                        F = D_[oD+J]
                        G = E_[oE+J] - HH*F
                        E_[oE+J] = G
                        for K in range(1, J + 1):
                            JK = JK + 1
                            A_[oA+JK] = A_[oA+JK] - F*E_[oE+K] - G*D_[oD+K]
                _p1 = 290
            if _p1 == 290:
                D_[oD+I] = A_[oA+IZ+1]
                A_[oA+IZ+1] = SCALE*sqrt(H)
            break
    return
