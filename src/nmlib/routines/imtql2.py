from .._rt import _sign, sqrt
from .pythag import pythag

def imtql2(_NM, _N, _D, _E, _Z, _IERR):
    """Compute the eigenvalues and eigenvectors of a symmetric tridiagonal matrix using the implicit QL method."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = J = K = L = M = II = MML = 0
    B = C = F = G = P = R = S = S1 = S2 = 0.0
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _j = 0
    IERR_[oIERR] = 0
    if N == 1:
        return
    _r1 = range(2, N + 1)
    for I in _r1:
        E_[oE+I-1] = E_[oE+I]
    else: I = _r1.start + len(_r1)*_r1.step
    E_[oE+N] = 0.0
    for L in range(1, N + 1):
        J = 0
        while True:
            _p2 = 0
            while True:
                if _p2 == 0:
                    _r3 = range(L, N + 1)
                    for M in _r3:
                        if M == N:
                            _p2 = 120
                            _j = 120
                            break
                        S1 = abs(D_[oD+M]) + abs(D_[oD+M+1])
                        S2 = S1 + abs(E_[oE+M])
                        if S2 == S1:
                            _p2 = 120
                            _j = 120
                            break
                    else: M = _r3.start + len(_r3)*_r3.step
                    if _j:
                        _j = 0; continue
                    _p2 = 120
                if _p2 == 120:
                    P = D_[oD+L]
                    if M != L:
                        if J == 30:
                            IERR_[oIERR] = L
                            return
                        J = J + 1
                        G = (D_[oD+L+1] - P)/(2.0*E_[oE+L])
                        R = pythag(([G], 0), ([1.0], 0))
                        G = D_[oD+M] - P + E_[oE+L]/(G + _sign(R, G))
                        S = 1.0
                        C = 1.0
                        P = 0.0
                        MML = M - L
                        for II in range(1, MML + 1):
                            I = M - II
                            F = S*E_[oE+I]
                            B = C*E_[oE+I]
                            if not abs(F) < abs(G):
                                C = G/F
                                R = sqrt(C*C + 1.0)
                                E_[oE+I+1] = F*R
                                S = 1.0/R
                                C = C*S
                            else:
                                S = F/G
                                R = sqrt(S*S + 1.0)
                                E_[oE+I+1] = G*R
                                C = 1.0/R
                                S = S*C
                            G = D_[oD+I+1] - P
                            R = (D_[oD+I] - G)*S + 2.0*C*B
                            P = S*R
                            D_[oD+I+1] = G + P
                            G = C*R - B
                            _r4 = range(1, N + 1)
                            for K in _r4:
                                F = Z_[oZ+K+(I + 1)*s1Z]
                                Z_[oZ+K+(I + 1)*s1Z] = S*Z_[oZ+K+I*s1Z] + C*F
                                Z_[oZ+K+I*s1Z] = C*Z_[oZ+K+I*s1Z] - S*F
                            else: K = _r4.start + len(_r4)*_r4.step
                        D_[oD+L] = D_[oD+L] - P
                        E_[oE+L] = G
                        E_[oE+M] = 0.0
                        _j = 105
                        break
                break
            if _j:
                _j = 0; continue
            break
    for II in range(2, N + 1):
        I = II - 1
        K = I
        P = D_[oD+I]
        _r5 = range(II, N + 1)
        for J in _r5:
            if not D_[oD+J] >= P:
                K = J
                P = D_[oD+J]
        else: J = _r5.start + len(_r5)*_r5.step
        if K != I:
            D_[oD+K] = D_[oD+I]
            D_[oD+I] = P
            _r6 = range(1, N + 1)
            for J in _r6:
                P = Z_[oZ+J+I*s1Z]
                Z_[oZ+J+I*s1Z] = Z_[oZ+J+K*s1Z]
                Z_[oZ+J+K*s1Z] = P
            else: J = _r6.start + len(_r6)*_r6.step
    return
