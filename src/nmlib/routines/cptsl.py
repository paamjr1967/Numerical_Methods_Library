from .._rt import _idiv, _imod

def cptsl(_N, _D, _E, _B):
    """Solve a positive definite tridiagonal linear system."""
    N = _N[0][_N[1]]
    K = KBM1 = KE = KF = KP1 = NM1 = NM1D2 = 0
    T1 = T2 = complex(0.0, 0.0)
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    if N == 1:
        B_[oB+1] = B_[oB+1]/D_[oD+1]
        return
    NM1 = N - 1
    NM1D2 = _idiv(NM1, 2)
    if N != 2:
        KBM1 = N - 1
        _r1 = range(1, NM1D2 + 1)
        for K in _r1:
            T1 = E_[oE+K].conjugate()/D_[oD+K]
            D_[oD+K+1] = D_[oD+K+1] - T1*E_[oE+K]
            B_[oB+K+1] = B_[oB+K+1] - T1*B_[oB+K]
            T2 = E_[oE+KBM1]/D_[oD+KBM1+1]
            D_[oD+KBM1] = D_[oD+KBM1] - T2*E_[oE+KBM1].conjugate()
            B_[oB+KBM1] = B_[oB+KBM1] - T2*B_[oB+KBM1+1]
            KBM1 = KBM1 - 1
        else: K = _r1.start + len(_r1)*_r1.step
    KP1 = NM1D2 + 1
    if _imod(N, 2) == 0:
        T1 = E_[oE+KP1].conjugate()/D_[oD+KP1]
        D_[oD+KP1+1] = D_[oD+KP1+1] - T1*E_[oE+KP1]
        B_[oB+KP1+1] = B_[oB+KP1+1] - T1*B_[oB+KP1]
        KP1 = KP1 + 1
    B_[oB+KP1] = B_[oB+KP1]/D_[oD+KP1]
    if N != 2:
        K = KP1 - 1
        KE = KP1 + NM1D2 - 1
        for KF in range(KP1, KE + 1):
            B_[oB+K] = (B_[oB+K] - E_[oE+K]*B_[oB+K+1])/D_[oD+K]
            B_[oB+KF+1] = (B_[oB+KF+1] - E_[oE+KF].conjugate()*B_[oB+KF])/D_[oD+KF+1]
            K = K - 1
    if _imod(N, 2) == 0:
        B_[oB+1] = (B_[oB+1] - E_[oE+1]*B_[oB+2])/D_[oD+1]
    return
