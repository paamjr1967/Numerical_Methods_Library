def cgtsl(_N, _C, _D, _E, _B, _INFO):
    """Solve a tridiagonal linear system."""
    N = _N[0][_N[1]]
    INFO_, oINFO = _INFO
    K = KB = KP1 = NM1 = NM2 = 0
    T = ZDUM = complex(0.0, 0.0)
    C_, oC_ = _C
    oC = oC_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    INFO_[oINFO] = 0
    C_[oC+1] = D_[oD+1]
    NM1 = N - 1
    if not NM1 < 1:
        D_[oD+1] = E_[oE+1]
        E_[oE+1] = complex(0.0, 0.0)
        E_[oE+N] = complex(0.0, 0.0)
        _r1 = range(1, NM1 + 1)
        for K in _r1:
            KP1 = K + 1
            if not CABS1(C_[oC+KP1]) < CABS1(C_[oC+K]):
                T = C_[oC+KP1]
                C_[oC+KP1] = C_[oC+K]
                C_[oC+K] = T
                T = D_[oD+KP1]
                D_[oD+KP1] = D_[oD+K]
                D_[oD+K] = T
                T = E_[oE+KP1]
                E_[oE+KP1] = E_[oE+K]
                E_[oE+K] = T
                T = B_[oB+KP1]
                B_[oB+KP1] = B_[oB+K]
                B_[oB+K] = T
            if CABS1(C_[oC+K]) == 0.0:
                INFO_[oINFO] = K
                return
            T = -(C_[oC+KP1]/C_[oC+K])
            C_[oC+KP1] = D_[oD+KP1] + T*D_[oD+K]
            D_[oD+KP1] = E_[oE+KP1] + T*E_[oE+K]
            E_[oE+KP1] = complex(0.0, 0.0)
            B_[oB+KP1] = B_[oB+KP1] + T*B_[oB+K]
        else: K = _r1.start + len(_r1)*_r1.step
    if CABS1(C_[oC+N]) == 0.0:
        INFO_[oINFO] = N
        return
    NM2 = N - 2
    B_[oB+N] = B_[oB+N]/C_[oC+N]
    if N != 1:
        B_[oB+NM1] = (B_[oB+NM1] - D_[oD+NM1]*B_[oB+N])/C_[oC+NM1]
        if not NM2 < 1:
            for KB in range(1, NM2 + 1):
                K = NM2 - KB + 1
                B_[oB+K] = (B_[oB+K] - D_[oD+K]*B_[oB+K+1] - E_[oE+K]*B_[oB+K+2])/C_[oC+K]
    return
