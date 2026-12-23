from .._rt import _sign, sqrt
from .pythag import pythag

def imtqlv(_N, _D, _E, _E2, _W, _IND, _IERR, _RV1):
    """Compute the eigenvalues of a symmetric tridiagonal matrix using the implicit QL method.  Eigenvectors may be computed later."""
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = J = K = L = M = II = MML = TAG = 0
    B = C = F = G = P = R = S = S1 = S2 = 0.0
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    RV1_, oRV1_ = _RV1
    oRV1 = oRV1_ - 1
    _j = 0
    IERR_[oIERR] = 0
    K = 0
    TAG = 0
    _r1 = range(1, N + 1)
    for I in _r1:
        W_[oW+I] = D_[oD+I]
        if I != 1:
            RV1_[oRV1+I-1] = E_[oE+I]
    else: I = _r1.start + len(_r1)*_r1.step
    E2_[oE2+1] = 0.0
    RV1_[oRV1+N] = 0.0
    for L in range(1, N + 1):
        _p2 = 0
        while True:
            if _p2 == 0:
                J = 0
                while True:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            _r4 = range(L, N + 1)
                            for M in _r4:
                                if M == N:
                                    _p3 = 120
                                    _j = 120
                                    break
                                S1 = abs(W_[oW+M]) + abs(W_[oW+M+1])
                                S2 = S1 + abs(RV1_[oRV1+M])
                                if S2 == S1:
                                    _p3 = 120
                                    _j = 120
                                    break
                                if E2_[oE2+M+1] == 0.0:
                                    _p3 = 125
                                    _j = 125
                                    break
                            else: M = _r4.start + len(_r4)*_r4.step
                            if _j:
                                _j = 0; continue
                            _p3 = 120
                        if _p3 == 120:
                            if M <= K:
                                _p3 = 130
                                continue
                            if M != N:
                                E2_[oE2+M+1] = 0.0
                            _p3 = 125
                        if _p3 == 125:
                            K = M
                            TAG = TAG + 1
                            _p3 = 130
                        if _p3 == 130:
                            P = W_[oW+L]
                            if M != L:
                                if J == 30:
                                    IERR_[oIERR] = L
                                    return
                                J = J + 1
                                G = (W_[oW+L+1] - P)/(2.0*RV1_[oRV1+L])
                                R = pythag(([G], 0), ([1.0], 0))
                                G = W_[oW+M] - P + RV1_[oRV1+L]/(G + _sign(R, G))
                                S = 1.0
                                C = 1.0
                                P = 0.0
                                MML = M - L
                                for II in range(1, MML + 1):
                                    I = M - II
                                    F = S*RV1_[oRV1+I]
                                    B = C*RV1_[oRV1+I]
                                    if not abs(F) < abs(G):
                                        C = G/F
                                        R = sqrt(C*C + 1.0)
                                        RV1_[oRV1+I+1] = F*R
                                        S = 1.0/R
                                        C = C*S
                                    else:
                                        S = F/G
                                        R = sqrt(S*S + 1.0)
                                        RV1_[oRV1+I+1] = G*R
                                        C = 1.0/R
                                        S = S*C
                                    G = W_[oW+I+1] - P
                                    R = (W_[oW+I] - G)*S + 2.0*C*B
                                    P = S*R
                                    W_[oW+I+1] = G + P
                                    G = C*R - B
                                W_[oW+L] = W_[oW+L] - P
                                RV1_[oRV1+L] = G
                                RV1_[oRV1+M] = 0.0
                                _j = 105
                                break
                        break
                    if _j:
                        _j = 0; continue
                    break
                if L != 1:
                    for II in range(2, L + 1):
                        I = L + 2 - II
                        if P >= W_[oW+I-1]:
                            _p2 = 270
                            _j = 270
                            break
                        W_[oW+I] = W_[oW+I-1]
                        IND_[oIND+I] = IND_[oIND+I-1]
                    if _j:
                        _j = 0; continue
                I = 1
                _p2 = 270
            if _p2 == 270:
                W_[oW+I] = P
                IND_[oIND+I] = TAG
            break
    return
