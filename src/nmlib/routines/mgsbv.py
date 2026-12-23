from .._rt import _common, _idiv
from .prvec import prvec
from .sdot import sdot

C_ML18JR = _common('ML18JR', 18)
C_ML5MCO = _common('ML5MCO', 7)

def mgsbv(_M, _N, _A, _IA, _NIV, _IFLAG, _S, _P, _IP, _INHOMO, _V, _W, _WCND):
    """Subsidiary to BVSUP"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    IA = _IA[0][_IA[1]]
    NIV_, oNIV = _NIV
    IFLAG_, oIFLAG = _IFLAG
    INHOMO = _INHOMO[0][_INHOMO[1]]
    WCND_, oWCND = _WCND
    JP = NP1 = M2 = J = I = IX = LIX = NIVN = NR = NN = LR = KD = 0
    KJ = NRM1 = JK = JY = NMNR = JZ = IZ = K = L = KP = IP1 = JQ = 0
    Y = VL = PSAVE = SV = T = RY = DOT = PJP = VNORM = 0.0
    A_, oA_ = _A
    s1A = IA
    oA = oA_ - s1A - 1
    S_, oS_ = _S
    oS = oS_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    IP_, oIP_ = _IP
    oIP = oIP_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if not (M > 0 and N > 0 and IA >= M):
                IFLAG_[oIFLAG] = 1
                return
            JP = 0
            IFLAG_[oIFLAG] = 0
            NP1 = N + 1
            Y = 0.0
            M2 = _idiv(M, 2)
            J = 0
            for I in range(1, N + 1):
                VL = sdot(_M, (A_, oA+I*s1A+1), ([1], 0), (A_, oA+I*s1A+1), ([1], 0))
                S_[oS+I] = VL
                if N != C_ML18JR[16]:
                    J = 2*I - 1
                    P_[oP+J] = VL
                    IP_[oIP+J] = J
                J = J + 1
                P_[oP+J] = VL
                IP_[oIP+J] = J
                if not VL <= Y:
                    Y = VL
                    IX = I
            if C_ML18JR[10] == 1:
                IX = 1
                Y = P_[oP+1]
            LIX = IX
            if N != C_ML18JR[16]:
                LIX = 2*IX - 1
            P_[oP+LIX] = P_[oP+1]
            S_[oS+NP1] = 0.0
            if INHOMO == 1:
                S_[oS+NP1] = sdot(_M, _V, ([1], 0), _V, ([1], 0))
            WCND_[oWCND] = 1.0
            NIVN = NIV_[oNIV]
            NIV_[oNIV] = 0
            if Y == 0.0:
                IFLAG_[oIFLAG] = 2
                WCND_[oWCND] = C_ML5MCO[2]
                return
            for NR in range(1, N + 1):
                if NIVN == NIV_[oNIV]:
                    _p1 = 150
                    _j = 150
                    break
                NIV_[oNIV] = NR
                if IX != NR:
                    NN = N
                    LIX = IX
                    LR = NR
                    if N != C_ML18JR[16]:
                        NN = C_ML18JR[16]
                        LIX = 2*IX - 1
                        LR = 2*NR - 1
                    if NR != 1:
                        KD = LIX - LR
                        KJ = LR
                        NRM1 = LR - 1
                        _r2 = range(1, NRM1 + 1)
                        for J in _r2:
                            PSAVE = P_[oP+KJ]
                            JK = KJ + KD
                            P_[oP+KJ] = P_[oP+JK]
                            P_[oP+JK] = PSAVE
                            KJ = KJ + NN - J
                        else: J = _r2.start + len(_r2)*_r2.step
                        JY = JK + NMNR
                        JZ = JY - KD
                        P_[oP+JY] = P_[oP+JZ]
                    IZ = IP_[oIP+LIX]
                    IP_[oIP+LIX] = IP_[oIP+LR]
                    IP_[oIP+LR] = IZ
                    SV = S_[oS+IX]
                    S_[oS+IX] = S_[oS+NR]
                    S_[oS+NR] = SV
                    if N != C_ML18JR[16]:
                        if NR != 1:
                            KJ = LR + 1
                            for K in range(1, NRM1 + 1):
                                PSAVE = P_[oP+KJ]
                                JK = KJ + KD
                                P_[oP+KJ] = P_[oP+JK]
                                P_[oP+JK] = PSAVE
                                KJ = KJ + C_ML18JR[16] - K
                        IZ = IP_[oIP+LIX+1]
                        IP_[oIP+LIX+1] = IP_[oIP+LR+1]
                        IP_[oIP+LR+1] = IZ
                    _r3 = range(1, M + 1)
                    for L in _r3:
                        T = A_[oA+L+IX*s1A]
                        A_[oA+L+IX*s1A] = A_[oA+L+NR*s1A]
                        A_[oA+L+NR*s1A] = T
                    else: L = _r3.start + len(_r3)*_r3.step
                JP = JP + 1
                P_[oP+JP] = Y
                RY = 1.0/Y
                NMNR = N - NR
                if N != C_ML18JR[16]:
                    NMNR = C_ML18JR[16] - (2*NR - 1)
                    JP = JP + 1
                    P_[oP+JP] = 0.0
                    KP = JP + NMNR
                    P_[oP+KP] = Y
                if not (NR == N or NIVN == NIV_[oNIV]):
                    Y = 0.0
                    IP1 = NR + 1
                    IX = IP1
                    _r4 = range(IP1, N + 1)
                    for J in _r4:
                        DOT = sdot(_M, (A_, oA+NR*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
                        JP = JP + 1
                        JQ = JP + NMNR
                        if N != C_ML18JR[16]:
                            JQ = JQ + NMNR - 1
                        P_[oP+JQ] = P_[oP+JP] - DOT*(DOT*RY)
                        P_[oP+JP] = DOT*RY
                        for I in range(1, M + 1):
                            A_[oA+I+J*s1A] = A_[oA+I+J*s1A] - P_[oP+JP]*A_[oA+I+NR*s1A]
                        if N != C_ML18JR[16]:
                            KP = JP + NMNR
                            JP = JP + 1
                            PJP = RY*prvec(_M, (A_, oA+NR*s1A+1), (A_, oA+J*s1A+1))
                            P_[oP+JP] = PJP
                            P_[oP+KP] = -PJP
                            KP = KP + 1
                            P_[oP+KP] = RY*DOT
                            for K in range(1, M2 + 1):
                                L = M2 + K
                                A_[oA+K+J*s1A] = A_[oA+K+J*s1A] - PJP*A_[oA+L+NR*s1A]
                                A_[oA+L+J*s1A] = A_[oA+L+J*s1A] + PJP*A_[oA+K+NR*s1A]
                            P_[oP+JQ] = P_[oP+JQ] - PJP*(PJP/RY)
                        if not P_[oP+JQ] > S_[oS+J]*C_ML5MCO[1]:
                            P_[oP+JQ] = sdot(_M, (A_, oA+J*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
                        if not P_[oP+JQ] <= Y:
                            Y = P_[oP+JQ]
                            IX = J
                    else: J = _r4.start + len(_r4)*_r4.step
                    if N != C_ML18JR[16]:
                        JP = KP
                    if C_ML18JR[10] == 1:
                        IX = IP1
                    Y = sdot(_M, (A_, oA+IX*s1A+1), ([1], 0), (A_, oA+IX*s1A+1), ([1], 0))
                    if Y <= C_ML5MCO[2]*S_[oS+IX]:
                        IFLAG_[oIFLAG] = 2
                        WCND_[oWCND] = C_ML5MCO[2]
                        return
                    WCND_[oWCND] = min(WCND_[oWCND], Y/S_[oS+IX])
                if INHOMO == 1:
                    LR = NR
                    if N != C_ML18JR[16]:
                        LR = 2*NR - 1
                    W_[oW+LR] = sdot(_M, (A_, oA+NR*s1A+1), ([1], 0), _V, ([1], 0))*RY
                    for I in range(1, M + 1):
                        V_[oV+I] = V_[oV+I] - W_[oW+LR]*A_[oA+I+NR*s1A]
                    if N == C_ML18JR[16]:
                        continue
                    LR = 2*NR
                    W_[oW+LR] = RY*prvec(_M, _V, (A_, oA+NR*s1A+1))
                    for K in range(1, M2 + 1):
                        L = M2 + K
                        V_[oV+K] = V_[oV+K] + W_[oW+LR]*A_[oA+L+NR*s1A]
                        V_[oV+L] = V_[oV+L] - W_[oW+LR]*A_[oA+K+NR*s1A]
            if _j:
                _j = 0; continue
            _p1 = 150
        if _p1 == 150:
            if INHOMO != 1:
                return
            if N > 1 and S_[oS+NP1] < 1.0:
                return
            VNORM = sdot(_M, _V, ([1], 0), _V, ([1], 0))
            if S_[oS+NP1] != 0.0:
                WCND_[oWCND] = min(WCND_[oWCND], VNORM/S_[oS+NP1])
            if VNORM >= C_ML5MCO[2]*S_[oS+NP1]:
                return
            IFLAG_[oIFLAG] = 2
            WCND_[oWCND] = C_ML5MCO[2]
            return
        break
