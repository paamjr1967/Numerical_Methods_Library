from .._rt import _sign, sqrt
from .pythag import pythag
from .r1mach import r1mach

MACHEP_ = [0.0]
FIRST_ = [True]

def tqlrat(_N, _D, _E2, _IERR):
    """Compute the eigenvalues of symmetric tridiagonal matrix using a rational variant of the QL method."""
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = J = L = M = II = L1 = MML = 0
    B = C = F = G = H = P = R = S = 0.0
    D_, oD_ = _D
    oD = oD_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    _j = 0
    if FIRST_[0]:
        MACHEP_[0] = r1mach(([4], 0))
    FIRST_[0] = False
    IERR_[oIERR] = 0
    if N == 1:
        return
    _r1 = range(2, N + 1)
    for I in _r1:
        E2_[oE2+I-1] = E2_[oE2+I]
    else: I = _r1.start + len(_r1)*_r1.step
    F = 0.0
    B = 0.0
    E2_[oE2+N] = 0.0
    for L in range(1, N + 1):
        _p2 = 0
        while True:
            if _p2 == 0:
                J = 0
                H = MACHEP_[0]*(abs(D_[oD+L]) + sqrt(E2_[oE2+L]))
                if not B > H:
                    B = H
                    C = B*B
                _r3 = range(L, N + 1)
                for M in _r3:
                    if E2_[oE2+M] <= C:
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
                        S = sqrt(E2_[oE2+L])
                        G = D_[oD+L]
                        P = (D_[oD+L1] - G)/(2.0*S)
                        R = pythag(([P], 0), ([1.0], 0))
                        D_[oD+L] = S/(P + _sign(R, P))
                        H = G - D_[oD+L]
                        _r4 = range(L1, N + 1)
                        for I in _r4:
                            D_[oD+I] = D_[oD+I] - H
                        else: I = _r4.start + len(_r4)*_r4.step
                        F = F + H
                        G = D_[oD+M]
                        if G == 0.0:
                            G = B
                        H = G
                        S = 0.0
                        MML = M - L
                        for II in range(1, MML + 1):
                            I = M - II
                            P = G*H
                            R = P + E2_[oE2+I]
                            E2_[oE2+I+1] = S*R
                            S = E2_[oE2+I]/R
                            D_[oD+I+1] = H + S*(H + D_[oD+I])
                            G = D_[oD+I] - E2_[oE2+I]/G
                            if G == 0.0:
                                G = B
                            H = G*P/R
                        E2_[oE2+L] = S*G
                        D_[oD+L] = H
                        if H == 0.0:
                            _p2 = 210
                            _j = 210
                            break
                        if abs(E2_[oE2+L]) <= abs(C/H):
                            _p2 = 210
                            _j = 210
                            break
                        E2_[oE2+L] = H*E2_[oE2+L]
                        if E2_[oE2+L] != 0.0:
                            continue
                        break
                    if _j:
                        _j = 0; continue
                _p2 = 210
            if _p2 == 210:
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
