from .._rt import _idiv
from .poisd2 import poisd2
from .poisn2 import poisn2
from .poisp2 import poisp2

def genbun(_NPEROD, _N, _MPEROD, _M, _A, _B, _C, _IDIMY, _Y, _IERROR, _W):
    """Solve by a cyclic reduction algorithm the linear system of equations that results from a finite difference approximation to certain 2-d elliptic PDE's on a centered grid ."""
    NPEROD = _NPEROD[0][_NPEROD[1]]
    N = _N[0][_N[1]]
    MPEROD = _MPEROD[0][_MPEROD[1]]
    M = _M[0][_M[1]]
    IDIMY = _IDIMY[0][_IDIMY[1]]
    IERROR_, oIERROR = _IERROR
    I = MP1 = IWBA = IWBB = IWBC = IWB2 = IWB3 = IWW1 = IWW2 = IWW3 = IWD = IWTCOS = 0
    IWP = K = J = MP = NP = IPSTOR = IREV = MH = MHM1 = MODD = MHPI = MHMI = 0
    NBY2 = MSKIP = 0
    A1 = 0.0
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    Y_, oY_ = _Y
    s1Y = IDIMY
    oY = oY_ - s1Y - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if M <= 2:
                IERROR_[oIERROR] = 1
            if N <= 2:
                IERROR_[oIERROR] = 2
            if IDIMY < M:
                IERROR_[oIERROR] = 3
            if NPEROD < 0 or NPEROD > 4:
                IERROR_[oIERROR] = 4
            if MPEROD < 0 or MPEROD > 1:
                IERROR_[oIERROR] = 5
            if MPEROD != 1:
                _r2 = range(2, M + 1)
                for I in _r2:
                    if A_[oA+I] != C_[oC+1]:
                        _p1 = 103
                        _j = 103
                        break
                    if C_[oC+I] != C_[oC+1]:
                        _p1 = 103
                        _j = 103
                        break
                    if B_[oB+I] != B_[oB+1]:
                        _p1 = 103
                        _j = 103
                        break
                else: I = _r2.start + len(_r2)*_r2.step
                if _j:
                    _j = 0; continue
                _p1 = 104
                continue
            if A_[oA+1] != 0.0 or C_[oC+M] != 0.0:
                IERROR_[oIERROR] = 7
            _p1 = 104
            continue
        if _p1 == 103:
            IERROR_[oIERROR] = 6
            _p1 = 104
        if _p1 == 104:
            if IERROR_[oIERROR] != 0:
                return
            MP1 = M + 1
            IWBA = MP1
            IWBB = IWBA + M
            IWBC = IWBB + M
            IWB2 = IWBC + M
            IWB3 = IWB2 + M
            IWW1 = IWB3 + M
            IWW2 = IWW1 + M
            IWW3 = IWW2 + M
            IWD = IWW3 + M
            IWTCOS = IWD + M
            IWP = IWTCOS + 4*N
            _r3 = range(1, M + 1)
            for I in _r3:
                K = IWBA + I - 1
                W_[oW+K] = -A_[oA+I]
                K = IWBC + I - 1
                W_[oW+K] = -C_[oC+I]
                K = IWBB + I - 1
                W_[oW+K] = 2.0 - B_[oB+I]
                for J in range(1, N + 1):
                    Y_[oY+I+J*s1Y] = -Y_[oY+I+J*s1Y]
            else: I = _r3.start + len(_r3)*_r3.step
            MP = MPEROD + 1
            NP = NPEROD + 1
            _t4 = MP
            if _t4 == 1:
                _p1 = 114
                continue
            if _t4 == 2:
                _p1 = 107
                continue
            _p1 = 107
        if _p1 == 107:
            _t5 = NP
            if _t5 == 1:
                _p1 = 108
                continue
            if _t5 == 2:
                _p1 = 109
                continue
            if _t5 == 3:
                _p1 = 110
                continue
            if _t5 == 4:
                _p1 = 111
                continue
            if _t5 == 5:
                _p1 = 123
                continue
            _p1 = 108
        if _p1 == 108:
            poisp2(_M, _N, (W_, oW+IWBA), (W_, oW+IWBB), (W_, oW+IWBC), _Y, _IDIMY, _W, (W_, oW+IWB2), (W_, oW+IWB3), (W_, oW+IWW1), (W_, oW+IWW2), (W_, oW+IWW3), (W_, oW+IWD), (W_, oW+IWTCOS), (W_, oW+IWP))
            _p1 = 112
            continue
        if _p1 == 109:
            poisd2(_M, _N, ([1], 0), (W_, oW+IWBA), (W_, oW+IWBB), (W_, oW+IWBC), _Y, _IDIMY, _W, (W_, oW+IWW1), (W_, oW+IWD), (W_, oW+IWTCOS), (W_, oW+IWP))
            _p1 = 112
            continue
        if _p1 == 110:
            poisn2(_M, _N, ([1], 0), ([2], 0), (W_, oW+IWBA), (W_, oW+IWBB), (W_, oW+IWBC), _Y, _IDIMY, _W, (W_, oW+IWB2), (W_, oW+IWB3), (W_, oW+IWW1), (W_, oW+IWW2), (W_, oW+IWW3), (W_, oW+IWD), (W_, oW+IWTCOS), (W_, oW+IWP))
            _p1 = 112
            continue
        if _p1 == 111:
            poisn2(_M, _N, ([1], 0), ([1], 0), (W_, oW+IWBA), (W_, oW+IWBB), (W_, oW+IWBC), _Y, _IDIMY, _W, (W_, oW+IWB2), (W_, oW+IWB3), (W_, oW+IWW1), (W_, oW+IWW2), (W_, oW+IWW3), (W_, oW+IWD), (W_, oW+IWTCOS), (W_, oW+IWP))
            _p1 = 112
        if _p1 == 112:
            IPSTOR = int(W_[oW+IWW1])
            IREV = 2
            if NPEROD == 4:
                _p1 = 124
                continue
            _p1 = 113
        if _p1 == 113:
            _t6 = MP
            if _t6 == 1:
                _p1 = 127
                continue
            if _t6 == 2:
                _p1 = 133
                continue
            _p1 = 114
        if _p1 == 114:
            MH = _idiv(M + 1, 2)
            MHM1 = MH - 1
            MODD = 1
            if MH*2 == M:
                MODD = 2
            for J in range(1, N + 1):
                _p7 = 0
                while True:
                    if _p7 == 0:
                        _r8 = range(1, MHM1 + 1)
                        for I in _r8:
                            MHPI = MH + I
                            MHMI = MH - I
                            W_[oW+I] = Y_[oY+MHMI+J*s1Y] - Y_[oY+MHPI+J*s1Y]
                            W_[oW+MHPI] = Y_[oY+MHMI+J*s1Y] + Y_[oY+MHPI+J*s1Y]
                        else: I = _r8.start + len(_r8)*_r8.step
                        W_[oW+MH] = 2.0*Y_[oY+MH+J*s1Y]
                        _t9 = MODD
                        if _t9 == 1:
                            _p7 = 117
                            continue
                        if _t9 == 2:
                            _p7 = 116
                            continue
                        _p7 = 116
                    if _p7 == 116:
                        W_[oW+M] = 2.0*Y_[oY+M+J*s1Y]
                        _p7 = 117
                    if _p7 == 117:
                        _r10 = range(1, M + 1)
                        for I in _r10:
                            Y_[oY+I+J*s1Y] = W_[oW+I]
                        else: I = _r10.start + len(_r10)*_r10.step
                    break
            K = IWBC + MHM1 - 1
            I = IWBA + MHM1
            W_[oW+K] = 0.0
            W_[oW+I] = 0.0
            W_[oW+K+1] = 2.0*W_[oW+K+1]
            _t11 = MODD
            if _t11 == 1:
                _p1 = 120
                continue
            if _t11 == 2:
                _p1 = 121
                continue
            _p1 = 120
        if _p1 == 120:
            K = IWBB + MHM1 - 1
            W_[oW+K] = W_[oW+K] - W_[oW+I-1]
            W_[oW+IWBC-1] = W_[oW+IWBC-1] + W_[oW+IWBB-1]
            _p1 = 122
            continue
        if _p1 == 121:
            W_[oW+IWBB-1] = W_[oW+K+1]
            _p1 = 122
        if _p1 == 122:
            _p1 = 107
            continue
        if _p1 == 123:
            IREV = 1
            NBY2 = _idiv(N, 2)
            _p1 = 124
        if _p1 == 124:
            for J in range(1, NBY2 + 1):
                MSKIP = N + 1 - J
                _r12 = range(1, M + 1)
                for I in _r12:
                    A1 = Y_[oY+I+J*s1Y]
                    Y_[oY+I+J*s1Y] = Y_[oY+I+MSKIP*s1Y]
                    Y_[oY+I+MSKIP*s1Y] = A1
                else: I = _r12.start + len(_r12)*_r12.step
            _t13 = IREV
            if _t13 == 1:
                _p1 = 110
                continue
            if _t13 == 2:
                _p1 = 113
                continue
            _p1 = 127
        if _p1 == 127:
            for J in range(1, N + 1):
                _p14 = 0
                while True:
                    if _p14 == 0:
                        _r15 = range(1, MHM1 + 1)
                        for I in _r15:
                            MHMI = MH - I
                            MHPI = MH + I
                            W_[oW+MHMI] = 0.5*(Y_[oY+MHPI+J*s1Y] + Y_[oY+I+J*s1Y])
                            W_[oW+MHPI] = 0.5*(Y_[oY+MHPI+J*s1Y] - Y_[oY+I+J*s1Y])
                        else: I = _r15.start + len(_r15)*_r15.step
                        W_[oW+MH] = 0.5*Y_[oY+MH+J*s1Y]
                        _t16 = MODD
                        if _t16 == 1:
                            _p14 = 130
                            continue
                        if _t16 == 2:
                            _p14 = 129
                            continue
                        _p14 = 129
                    if _p14 == 129:
                        W_[oW+M] = 0.5*Y_[oY+M+J*s1Y]
                        _p14 = 130
                    if _p14 == 130:
                        _r17 = range(1, M + 1)
                        for I in _r17:
                            Y_[oY+I+J*s1Y] = W_[oW+I]
                        else: I = _r17.start + len(_r17)*_r17.step
                    break
            _p1 = 133
        if _p1 == 133:
            W_[oW+1] = float(IPSTOR + IWP - 1)
            return
        break
