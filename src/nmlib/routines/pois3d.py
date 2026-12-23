from .._rt import _idiv
from .pos3d1 import pos3d1

def pois3d(_LPEROD, _L, _C1, _MPEROD, _M, _C2, _NPEROD, _N, _A, _B, _C, _LDIMF, _MDIMF, _F, _IERROR, _W):
    """Solve a three-dimensional block tridiagonal linear system which arises from a finite difference approximation to a three-dimensional Poisson equation using the Fourier transform package FFTPAK written by Paul Swarztrauber."""
    LPEROD = _LPEROD[0][_LPEROD[1]]
    L = _L[0][_L[1]]
    C1 = _C1[0][_C1[1]]
    MPEROD = _MPEROD[0][_MPEROD[1]]
    M = _M[0][_M[1]]
    C2 = _C2[0][_C2[1]]
    NPEROD = _NPEROD[0][_NPEROD[1]]
    N = _N[0][_N[1]]
    LDIMF = _LDIMF[0][_LDIMF[1]]
    MDIMF = _MDIMF[0][_MDIMF[1]]
    IERROR_, oIERROR = _IERROR
    LP = MP = NP = K = IWYRT = IWT = IWD = IWBB = IWX = IWY = NH = NHM1 = 0
    NODD = I = J = NHPK = NHMK = 0
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    F_, oF_ = _F
    s1F = LDIMF
    s2F = s1F*MDIMF
    oF = oF_ - s1F - s2F - 1
    W_, oW_ = _W
    oW = oW_ - 1
    SAVE = [0.0]*6
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            LP = LPEROD + 1
            MP = MPEROD + 1
            NP = NPEROD + 1
            IERROR_[oIERROR] = 0
            if LP < 1 or LP > 5:
                IERROR_[oIERROR] = 1
            if L < 3:
                IERROR_[oIERROR] = 2
            if MP < 1 or MP > 5:
                IERROR_[oIERROR] = 3
            if M < 3:
                IERROR_[oIERROR] = 4
            if NP < 1 or NP > 2:
                IERROR_[oIERROR] = 5
            if N < 3:
                IERROR_[oIERROR] = 6
            if LDIMF < L:
                IERROR_[oIERROR] = 7
            if MDIMF < M:
                IERROR_[oIERROR] = 8
            if NP == 1:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        for K in range(1, N + 1):
                            if A_[oA+K] != C_[oC+1]:
                                _p2 = 102
                                _j = 102
                                break
                            if C_[oC+K] != C_[oC+1]:
                                _p2 = 102
                                _j = 102
                                break
                            if B_[oB+K] != B_[oB+1]:
                                _p2 = 102
                                _j = 102
                                break
                        if _j:
                            _j = 0; continue
                        _p1 = 104
                        _j = 104
                        break
                    if _p2 == 102:
                        IERROR_[oIERROR] = 9
                    break
                if _j:
                    _j = 0; continue
            if NPEROD == 1 and (A_[oA+1] != 0.0 or C_[oC+N] != 0.0):
                IERROR_[oIERROR] = 10
            _p1 = 104
        if _p1 == 104:
            if IERROR_[oIERROR] == 0:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        IWYRT = L + 1
                        IWT = IWYRT + M
                        IWD = IWT + max(L, M, N) + 1
                        IWBB = IWD + N
                        IWX = IWBB + N
                        IWY = IWX + 7*_idiv(L + 1, 2) + 15
                        _t4 = NP
                        if _t4 == 1:
                            _p3 = 105
                            continue
                        if _t4 == 2:
                            _p3 = 114
                            continue
                        _p3 = 105
                    if _p3 == 105:
                        NH = _idiv(N + 1, 2)
                        NHM1 = NH - 1
                        NODD = 1
                        if 2*NH == N:
                            NODD = 2
                        for I in range(1, L + 1):
                            for J in range(1, M + 1):
                                _p5 = 0
                                while True:
                                    if _p5 == 0:
                                        for K in range(1, NHM1 + 1):
                                            NHPK = NH + K
                                            NHMK = NH - K
                                            W_[oW+K] = F_[oF+I+J*s1F+NHMK*s2F] - F_[oF+I+J*s1F+NHPK*s2F]
                                            W_[oW+NHPK] = F_[oF+I+J*s1F+NHMK*s2F] + F_[oF+I+J*s1F+NHPK*s2F]
                                        W_[oW+NH] = 2.0*F_[oF+I+J*s1F+NH*s2F]
                                        _t6 = NODD
                                        if _t6 == 1:
                                            _p5 = 108
                                            continue
                                        if _t6 == 2:
                                            _p5 = 107
                                            continue
                                        _p5 = 107
                                    if _p5 == 107:
                                        W_[oW+N] = 2.0*F_[oF+I+J*s1F+N*s2F]
                                        _p5 = 108
                                    if _p5 == 108:
                                        for K in range(1, N + 1):
                                            F_[oF+I+J*s1F+K*s2F] = W_[oW+K]
                                    break
                        SAVE[0] = C_[oC+NHM1]
                        SAVE[1] = A_[oA+NH]
                        SAVE[2] = C_[oC+NH]
                        SAVE[3] = B_[oB+NHM1]
                        SAVE[4] = B_[oB+N]
                        SAVE[5] = A_[oA+N]
                        C_[oC+NHM1] = 0.0
                        A_[oA+NH] = 0.0
                        C_[oC+NH] = 2.0*C_[oC+NH]
                        _t7 = NODD
                        if _t7 == 1:
                            _p3 = 112
                            continue
                        if _t7 == 2:
                            _p3 = 113
                            continue
                        _p3 = 112
                    if _p3 == 112:
                        B_[oB+NHM1] = B_[oB+NHM1] - A_[oA+NH-1]
                        B_[oB+N] = B_[oB+N] + A_[oA+N]
                        _p3 = 114
                        continue
                    if _p3 == 113:
                        A_[oA+N] = C_[oC+NH]
                        _p3 = 114
                    if _p3 == 114:
                        pos3d1(([LP], 0), _L, ([MP], 0), _M, _N, _A, _B, _C, _LDIMF, _MDIMF, _F, _W, (W_, oW+IWYRT), (W_, oW+IWT), (W_, oW+IWD), (W_, oW+IWX), (W_, oW+IWY), _C1, _C2, (W_, oW+IWBB))
                        _t8 = NP
                        if _t8 == 1:
                            _p3 = 115
                            continue
                        if _t8 == 2:
                            _p1 = 122
                            _j = 122
                            break
                        _p3 = 115
                    if _p3 == 115:
                        for I in range(1, L + 1):
                            for J in range(1, M + 1):
                                _p9 = 0
                                while True:
                                    if _p9 == 0:
                                        for K in range(1, NHM1 + 1):
                                            NHMK = NH - K
                                            NHPK = NH + K
                                            W_[oW+NHMK] = 0.5*(F_[oF+I+J*s1F+NHPK*s2F] + F_[oF+I+J*s1F+K*s2F])
                                            W_[oW+NHPK] = 0.5*(F_[oF+I+J*s1F+NHPK*s2F] - F_[oF+I+J*s1F+K*s2F])
                                        W_[oW+NH] = 0.5*F_[oF+I+J*s1F+NH*s2F]
                                        _t10 = NODD
                                        if _t10 == 1:
                                            _p9 = 118
                                            continue
                                        if _t10 == 2:
                                            _p9 = 117
                                            continue
                                        _p9 = 117
                                    if _p9 == 117:
                                        W_[oW+N] = 0.5*F_[oF+I+J*s1F+N*s2F]
                                        _p9 = 118
                                    if _p9 == 118:
                                        for K in range(1, N + 1):
                                            F_[oF+I+J*s1F+K*s2F] = W_[oW+K]
                                    break
                        C_[oC+NHM1] = SAVE[0]
                        A_[oA+NH] = SAVE[1]
                        C_[oC+NH] = SAVE[2]
                        B_[oB+NHM1] = SAVE[3]
                        B_[oB+N] = SAVE[4]
                        A_[oA+N] = SAVE[5]
                    break
                if _j:
                    _j = 0; continue
            _p1 = 122
        if _p1 == 122:
            return
        break
