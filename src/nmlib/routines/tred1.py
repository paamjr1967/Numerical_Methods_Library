from .._rt import _sign, sqrt

def tred1(_NM, _N, _A, _D, _E, _E2):
    """Reduce a real symmetric matrix to symmetric tridiagonal matrix using orthogonal similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    I = J = K = L = II = JP1 = 0
    F = G = H = SCALE = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    _r1 = range(1, N + 1)
    for I in _r1:
        D_[oD+I] = A_[oA+I+I*s1A]
    else: I = _r1.start + len(_r1)*_r1.step
    for II in range(1, N + 1):
        _p2 = 0
        while True:
            if _p2 == 0:
                I = N + 1 - II
                L = I - 1
                H = 0.0
                SCALE = 0.0
                if not L < 1:
                    for K in range(1, L + 1):
                        SCALE = SCALE + abs(A_[oA+I+K*s1A])
                    if SCALE != 0.0:
                        _p2 = 140
                        continue
                E_[oE+I] = 0.0
                E2_[oE2+I] = 0.0
                _p2 = 290
                continue
            if _p2 == 140:
                for K in range(1, L + 1):
                    A_[oA+I+K*s1A] = A_[oA+I+K*s1A]/SCALE
                    H = H + A_[oA+I+K*s1A]*A_[oA+I+K*s1A]
                E2_[oE2+I] = SCALE*SCALE*H
                F = A_[oA+I+L*s1A]
                G = -_sign(sqrt(H), F)
                E_[oE+I] = SCALE*G
                H = H - F*G
                A_[oA+I+L*s1A] = F - G
                if L != 1:
                    F = 0.0
                    for J in range(1, L + 1):
                        G = 0.0
                        for K in range(1, J + 1):
                            G = G + A_[oA+J+K*s1A]*A_[oA+I+K*s1A]
                        JP1 = J + 1
                        if not L < JP1:
                            for K in range(JP1, L + 1):
                                G = G + A_[oA+K+J*s1A]*A_[oA+I+K*s1A]
                        E_[oE+J] = G/H
                        F = F + E_[oE+J]*A_[oA+I+J*s1A]
                    H = F/(H + H)
                    for J in range(1, L + 1):
                        F = A_[oA+I+J*s1A]
                        G = E_[oE+J] - H*F
                        E_[oE+J] = G
                        for K in range(1, J + 1):
                            A_[oA+J+K*s1A] = A_[oA+J+K*s1A] - F*E_[oE+K] - G*A_[oA+I+K*s1A]
                for K in range(1, L + 1):
                    A_[oA+I+K*s1A] = SCALE*A_[oA+I+K*s1A]
                _p2 = 290
            if _p2 == 290:
                H = D_[oD+I]
                D_[oD+I] = A_[oA+I+I*s1A]
                A_[oA+I+I*s1A] = H
            break
    return
