from .._rt import _sign, sqrt

def tred2(_NM, _N, _A, _D, _E, _Z):
    """Reduce a real symmetric matrix to a symmetric tridiagonal matrix using and accumulating orthogonal transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    I = J = K = L = II = JP1 = 0
    F = G = H = HH = SCALE = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _r1 = range(1, N + 1)
    for I in _r1:
        for J in range(1, I + 1):
            Z_[oZ+I+J*s1Z] = A_[oA+I+J*s1A]
    else: I = _r1.start + len(_r1)*_r1.step
    if N != 1:
        for II in range(2, N + 1):
            _p2 = 0
            while True:
                if _p2 == 0:
                    I = N + 2 - II
                    L = I - 1
                    H = 0.0
                    SCALE = 0.0
                    if not L < 2:
                        for K in range(1, L + 1):
                            SCALE = SCALE + abs(Z_[oZ+I+K*s1Z])
                        if SCALE != 0.0:
                            _p2 = 140
                            continue
                    E_[oE+I] = Z_[oZ+I+L*s1Z]
                    _p2 = 290
                    continue
                if _p2 == 140:
                    for K in range(1, L + 1):
                        Z_[oZ+I+K*s1Z] = Z_[oZ+I+K*s1Z]/SCALE
                        H = H + Z_[oZ+I+K*s1Z]*Z_[oZ+I+K*s1Z]
                    F = Z_[oZ+I+L*s1Z]
                    G = -_sign(sqrt(H), F)
                    E_[oE+I] = SCALE*G
                    H = H - F*G
                    Z_[oZ+I+L*s1Z] = F - G
                    F = 0.0
                    for J in range(1, L + 1):
                        Z_[oZ+J+I*s1Z] = Z_[oZ+I+J*s1Z]/H
                        G = 0.0
                        for K in range(1, J + 1):
                            G = G + Z_[oZ+J+K*s1Z]*Z_[oZ+I+K*s1Z]
                        JP1 = J + 1
                        if not L < JP1:
                            for K in range(JP1, L + 1):
                                G = G + Z_[oZ+K+J*s1Z]*Z_[oZ+I+K*s1Z]
                        E_[oE+J] = G/H
                        F = F + E_[oE+J]*Z_[oZ+I+J*s1Z]
                    HH = F/(H + H)
                    for J in range(1, L + 1):
                        F = Z_[oZ+I+J*s1Z]
                        G = E_[oE+J] - HH*F
                        E_[oE+J] = G
                        for K in range(1, J + 1):
                            Z_[oZ+J+K*s1Z] = Z_[oZ+J+K*s1Z] - F*E_[oE+K] - G*Z_[oZ+I+K*s1Z]
                    _p2 = 290
                if _p2 == 290:
                    D_[oD+I] = H
                break
    D_[oD+1] = 0.0
    E_[oE+1] = 0.0
    _r3 = range(1, N + 1)
    for I in _r3:
        L = I - 1
        if D_[oD+I] != 0.0:
            for J in range(1, L + 1):
                G = 0.0
                for K in range(1, L + 1):
                    G = G + Z_[oZ+I+K*s1Z]*Z_[oZ+K+J*s1Z]
                for K in range(1, L + 1):
                    Z_[oZ+K+J*s1Z] = Z_[oZ+K+J*s1Z] - G*Z_[oZ+K+I*s1Z]
        D_[oD+I] = Z_[oZ+I+I*s1Z]
        Z_[oZ+I+I*s1Z] = 1.0
        if not L < 1:
            for J in range(1, L + 1):
                Z_[oZ+I+J*s1Z] = 0.0
                Z_[oZ+J+I*s1Z] = 0.0
    else: I = _r3.start + len(_r3)*_r3.step
    return
