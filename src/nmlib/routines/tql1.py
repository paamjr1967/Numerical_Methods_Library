from .._rt import _sign, sqrt
from .pythag import pythag

def tql1(_N, _D, _E, _IERR):
    """Compute the eigenvalues of symmetric tridiagonal matrix by the QL method."""
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = J = L = M = II = L1 = L2 = MML = 0
    B = C = C2 = C3 = DL1 = EL1 = F = G = H = P = R = S = 0.0
    S2 = 0.0
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    _j = 0
    IERR_[oIERR] = 0
    if N == 1:
        return
    _r1 = range(2, N + 1)
    for I in _r1:
        E_[oE+I-1] = E_[oE+I]
    else: I = _r1.start + len(_r1)*_r1.step
    F = 0.0
    B = 0.0
    E_[oE+N] = 0.0
    for L in range(1, N + 1):
        _p2 = 0
        while True:
            if _p2 == 0:
                J = 0
                H = abs(D_[oD+L]) + abs(E_[oE+L])
                if B < H:
                    B = H
                _r3 = range(L, N + 1)
                for M in _r3:
                    if B + abs(E_[oE+M]) == B:
                        _p2 = 120
                        _j = 120
                        break
                else: M = _r3.start + len(_r3)*_r3.step
                if _j:
                    _j = 0; continue
                _p2 = 120
            if _p2 == 120:
                if M != L:
                    while True:
                        if J == 30:
                            IERR_[oIERR] = L
                            return
                        J = J + 1
                        L1 = L + 1
                        L2 = L1 + 1
                        G = D_[oD+L]
                        P = (D_[oD+L1] - G)/(2.0*E_[oE+L])
                        R = pythag(([P], 0), ([1.0], 0))
                        D_[oD+L] = E_[oE+L]/(P + _sign(R, P))
                        D_[oD+L1] = E_[oE+L]*(P + _sign(R, P))
                        DL1 = D_[oD+L1]
                        H = G - D_[oD+L]
                        if not L2 > N:
                            _r4 = range(L2, N + 1)
                            for I in _r4:
                                D_[oD+I] = D_[oD+I] - H
                            else: I = _r4.start + len(_r4)*_r4.step
                        F = F + H
                        P = D_[oD+M]
                        C = 1.0
                        C2 = C
                        EL1 = E_[oE+L1]
                        S = 0.0
                        MML = M - L
                        for II in range(1, MML + 1):
                            C3 = C2
                            C2 = C
                            S2 = S
                            I = M - II
                            G = C*E_[oE+I]
                            H = C*P
                            if not abs(P) < abs(E_[oE+I]):
                                C = E_[oE+I]/P
                                R = sqrt(C*C + 1.0)
                                E_[oE+I+1] = S*P*R
                                S = C/R
                                C = 1.0/R
                            else:
                                C = P/E_[oE+I]
                                R = sqrt(C*C + 1.0)
                                E_[oE+I+1] = S*E_[oE+I]*R
                                S = 1.0/R
                                C = C*S
                            P = C*D_[oD+I] - S*G
                            D_[oD+I+1] = H + S*(C*G + S*D_[oD+I])
                        P = -(S*S2*C3*EL1*E_[oE+L]/DL1)
                        E_[oE+L] = S*P
                        D_[oD+L] = C*P
                        if B + abs(E_[oE+L]) > B:
                            continue
                        break
                P = D_[oD+L] + F
                if L != 1:
                    for II in range(2, L + 1):
                        I = L + 2 - II
                        if P >= D_[oD+I-1]:
                            _p2 = 270
                            _j = 270
                            break
                        D_[oD+I] = D_[oD+I-1]
                    if _j:
                        _j = 0; continue
                I = 1
                _p2 = 270
            if _p2 == 270:
                D_[oD+I] = P
            break
    return
