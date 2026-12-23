from .._rt import sqrt
from .pythag import pythag

def htrid3(_NM, _N, _A, _D, _E, _E2, _TAU):
    """Reduce a complex Hermitian (packed) matrix to a real symmetric tridiagonal matrix by unitary similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    I = J = K = L = II = JM1 = JP1 = 0
    F = G = H = FI = GI = HH = SI = SCALE = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    TAU_, oTAU_ = _TAU
    oTAU = oTAU_ - 3
    TAU_[oTAU+N*2+1] = 1.0
    TAU_[oTAU+N*2+2] = 0.0
    for II in range(1, N + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                I = N + 1 - II
                L = I - 1
                H = 0.0
                SCALE = 0.0
                if not L < 1:
                    for K in range(1, L + 1):
                        SCALE = SCALE + abs(A_[oA+I+K*s1A]) + abs(A_[oA+K+I*s1A])
                    if SCALE != 0.0:
                        _p1 = 140
                        continue
                    TAU_[oTAU+L*2+1] = 1.0
                    TAU_[oTAU+L*2+2] = 0.0
                E_[oE+I] = 0.0
                E2_[oE2+I] = 0.0
                _p1 = 290
                continue
            if _p1 == 140:
                for K in range(1, L + 1):
                    A_[oA+I+K*s1A] = A_[oA+I+K*s1A]/SCALE
                    A_[oA+K+I*s1A] = A_[oA+K+I*s1A]/SCALE
                    H = H + A_[oA+I+K*s1A]*A_[oA+I+K*s1A] + A_[oA+K+I*s1A]*A_[oA+K+I*s1A]
                E2_[oE2+I] = SCALE*SCALE*H
                G = sqrt(H)
                E_[oE+I] = SCALE*G
                F = pythag((A_, oA+I+L*s1A), (A_, oA+L+I*s1A))
                if F != 0.0:
                    TAU_[oTAU+L*2+1] = (A_[oA+L+I*s1A]*TAU_[oTAU+I*2+2] - A_[oA+I+L*s1A]*TAU_[oTAU+I*2+1])/F
                    SI = (A_[oA+I+L*s1A]*TAU_[oTAU+I*2+2] + A_[oA+L+I*s1A]*TAU_[oTAU+I*2+1])/F
                    H = H + F*G
                    G = 1.0 + G/F
                    A_[oA+I+L*s1A] = G*A_[oA+I+L*s1A]
                    A_[oA+L+I*s1A] = G*A_[oA+L+I*s1A]
                    if L == 1:
                        _p1 = 270
                        continue
                else:
                    TAU_[oTAU+L*2+1] = -TAU_[oTAU+I*2+1]
                    SI = TAU_[oTAU+I*2+2]
                    A_[oA+I+L*s1A] = G
                F = 0.0
                for J in range(1, L + 1):
                    G = 0.0
                    GI = 0.0
                    if J != 1:
                        JM1 = J - 1
                        for K in range(1, JM1 + 1):
                            G = G + A_[oA+J+K*s1A]*A_[oA+I+K*s1A] + A_[oA+K+J*s1A]*A_[oA+K+I*s1A]
                            GI = GI - A_[oA+J+K*s1A]*A_[oA+K+I*s1A] + A_[oA+K+J*s1A]*A_[oA+I+K*s1A]
                    G = G + A_[oA+J+J*s1A]*A_[oA+I+J*s1A]
                    GI = GI - A_[oA+J+J*s1A]*A_[oA+J+I*s1A]
                    JP1 = J + 1
                    if not L < JP1:
                        for K in range(JP1, L + 1):
                            G = G + A_[oA+K+J*s1A]*A_[oA+I+K*s1A] - A_[oA+J+K*s1A]*A_[oA+K+I*s1A]
                            GI = GI - A_[oA+K+J*s1A]*A_[oA+K+I*s1A] - A_[oA+J+K*s1A]*A_[oA+I+K*s1A]
                    E_[oE+J] = G/H
                    TAU_[oTAU+J*2+2] = GI/H
                    F = F + E_[oE+J]*A_[oA+I+J*s1A] - TAU_[oTAU+J*2+2]*A_[oA+J+I*s1A]
                HH = F/(H + H)
                for J in range(1, L + 1):
                    F = A_[oA+I+J*s1A]
                    G = E_[oE+J] - HH*F
                    E_[oE+J] = G
                    FI = -A_[oA+J+I*s1A]
                    GI = TAU_[oTAU+J*2+2] - HH*FI
                    TAU_[oTAU+J*2+2] = -GI
                    A_[oA+J+J*s1A] = A_[oA+J+J*s1A] - 2.0*(F*G + FI*GI)
                    if J != 1:
                        JM1 = J - 1
                        for K in range(1, JM1 + 1):
                            A_[oA+J+K*s1A] = A_[oA+J+K*s1A] - F*E_[oE+K] - G*A_[oA+I+K*s1A] + FI*TAU_[oTAU+K*2+2] + GI*A_[oA+K+I*s1A]
                            A_[oA+K+J*s1A] = A_[oA+K+J*s1A] - F*TAU_[oTAU+K*2+2] - G*A_[oA+K+I*s1A] - FI*E_[oE+K] - GI*A_[oA+I+K*s1A]
                _p1 = 270
            if _p1 == 270:
                for K in range(1, L + 1):
                    A_[oA+I+K*s1A] = SCALE*A_[oA+I+K*s1A]
                    A_[oA+K+I*s1A] = SCALE*A_[oA+K+I*s1A]
                TAU_[oTAU+L*2+2] = -SI
                _p1 = 290
            if _p1 == 290:
                D_[oD+I] = A_[oA+I+I*s1A]
                A_[oA+I+I*s1A] = SCALE*sqrt(H)
            break
    return
