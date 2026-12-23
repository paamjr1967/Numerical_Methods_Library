from .._rt import cos, sin
from .genbun import genbun
from .pimach import pimach
from .poistg import poistg

def hstssp(_A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve the standard five-point finite difference approximation on a staggered grid to the Helmholtz equation in spherical coordinates and on the surface of the unit sphere (radius of 1)."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    C = _C[0][_C[1]]
    D = _D[0][_D[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    IDIMF = _IDIMF[0][_IDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_, oIERROR = _IERROR
    IERR1_ = [0]
    PI = DUM = DELTAR = DLRSQ = DELTHT = DLTHSQ = A1 = A2 = A3 = 0.0
    NP = ISW = JSW = MB = IWB = IWC = IWR = IWS = I = J = MM1 = K = 0
    LP = 0
    BDA_, oBDA_ = _BDA
    oBDA = oBDA_ - 1
    BDB_, oBDB_ = _BDB
    oBDB = oBDB_ - 1
    BDC_, oBDC_ = _BDC
    oBDC = oBDC_ - 1
    BDD_, oBDD_ = _BDD
    oBDD = oBDD_ - 1
    F_, oF_ = _F
    s1F = IDIMF
    oF = oF_ - s1F - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            PI = pimach(([DUM], 0))
            if A < 0.0 or B > PI:
                IERROR_[oIERROR] = 1
            if A >= B:
                IERROR_[oIERROR] = 2
            if MBDCND <= 0 or MBDCND > 9:
                IERROR_[oIERROR] = 3
            if C >= D:
                IERROR_[oIERROR] = 4
            if N <= 2:
                IERROR_[oIERROR] = 5
            if NBDCND < 0 or NBDCND >= 5:
                IERROR_[oIERROR] = 6
            if A > 0.0 and (MBDCND == 5 or MBDCND == 6 or MBDCND == 9):
                IERROR_[oIERROR] = 7
            if A == 0.0 and (MBDCND == 3 or MBDCND == 4 or MBDCND == 8):
                IERROR_[oIERROR] = 8
            if B < PI and MBDCND >= 7:
                IERROR_[oIERROR] = 9
            if B == PI and (MBDCND == 2 or MBDCND == 3 or MBDCND == 6):
                IERROR_[oIERROR] = 10
            if MBDCND >= 5 and (NBDCND == 1 or NBDCND == 2 or NBDCND == 4):
                IERROR_[oIERROR] = 11
            if IDIMF < M:
                IERROR_[oIERROR] = 12
            if M <= 2:
                IERROR_[oIERROR] = 13
            if IERROR_[oIERROR] != 0:
                return
            DELTAR = (B - A)/M
            DLRSQ = DELTAR*DELTAR
            DELTHT = (D - C)/N
            DLTHSQ = DELTHT*DELTHT
            NP = NBDCND + 1
            ISW = 1
            JSW = 1
            MB = MBDCND
            if ELMBDA == 0.0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        _t3 = MBDCND
                        if _t3 == 1:
                            _p2 = 101
                            continue
                        if _t3 == 2:
                            _p2 = 102
                            continue
                        if _t3 == 3:
                            _p1 = 105
                            _j = 105
                            break
                        if _t3 == 4:
                            _p2 = 103
                            continue
                        if _t3 == 5:
                            _p2 = 101
                            continue
                        if _t3 == 6:
                            _p1 = 105
                            _j = 105
                            break
                        if _t3 == 7:
                            _p2 = 101
                            continue
                        if _t3 == 8:
                            _p1 = 105
                            _j = 105
                            break
                        if _t3 == 9:
                            _p1 = 105
                            _j = 105
                            break
                        _p2 = 101
                    if _p2 == 101:
                        if A != 0.0 or B != PI:
                            _p1 = 105
                            _j = 105
                            break
                        MB = 9
                        _p2 = 104
                        continue
                    if _p2 == 102:
                        if A != 0.0:
                            _p1 = 105
                            _j = 105
                            break
                        MB = 6
                        _p2 = 104
                        continue
                    if _p2 == 103:
                        if B != PI:
                            _p1 = 105
                            _j = 105
                            break
                        MB = 8
                        _p2 = 104
                    if _p2 == 104:
                        JSW = 2
                    break
                if _j:
                    _j = 0; continue
            _p1 = 105
        if _p1 == 105:
            IWB = M
            IWC = IWB + M
            IWR = IWC + M
            IWS = IWR + M
            for I in range(1, M + 1):
                J = IWR + I
                W_[oW+J] = sin(A + (I - 0.5)*DELTAR)
                W_[oW+I] = sin(A + (I - 1)*DELTAR)/DLRSQ
            MM1 = M - 1
            for I in range(1, MM1 + 1):
                K = IWC + I
                W_[oW+K] = W_[oW+I+1]
                J = IWR + I
                K = IWB + I
                W_[oW+K] = ELMBDA*W_[oW+J] - (W_[oW+I] + W_[oW+I+1])
            W_[oW+IWR] = sin(B)/DLRSQ
            W_[oW+IWC] = ELMBDA*W_[oW+IWS] - (W_[oW+M] + W_[oW+IWR])
            for I in range(1, M + 1):
                J = IWR + I
                A1 = W_[oW+J]
                _r4 = range(1, N + 1)
                for J in _r4:
                    F_[oF+I+J*s1F] = A1*F_[oF+I+J*s1F]
                else: J = _r4.start + len(_r4)*_r4.step
            _t5 = MB
            if _t5 == 1:
                _p1 = 110
                continue
            if _t5 == 2:
                _p1 = 110
                continue
            if _t5 == 3:
                _p1 = 112
                continue
            if _t5 == 4:
                _p1 = 112
                continue
            if _t5 == 5:
                _p1 = 114
                continue
            if _t5 == 6:
                _p1 = 114
                continue
            if _t5 == 7:
                _p1 = 110
                continue
            if _t5 == 8:
                _p1 = 112
                continue
            if _t5 == 9:
                _p1 = 114
                continue
            _p1 = 110
        if _p1 == 110:
            A1 = 2.0*W_[oW+1]
            W_[oW+IWB+1] = W_[oW+IWB+1] - W_[oW+1]
            _r6 = range(1, N + 1)
            for J in _r6:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] - A1*BDA_[oBDA+J]
            else: J = _r6.start + len(_r6)*_r6.step
            _p1 = 114
            continue
        if _p1 == 112:
            A1 = DELTAR*W_[oW+1]
            W_[oW+IWB+1] = W_[oW+IWB+1] + W_[oW+1]
            _r7 = range(1, N + 1)
            for J in _r7:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + A1*BDA_[oBDA+J]
            else: J = _r7.start + len(_r7)*_r7.step
            _p1 = 114
        if _p1 == 114:
            _t8 = MB
            if _t8 == 1:
                _p1 = 115
                continue
            if _t8 == 2:
                _p1 = 117
                continue
            if _t8 == 3:
                _p1 = 117
                continue
            if _t8 == 4:
                _p1 = 115
                continue
            if _t8 == 5:
                _p1 = 115
                continue
            if _t8 == 6:
                _p1 = 117
                continue
            if _t8 == 7:
                _p1 = 119
                continue
            if _t8 == 8:
                _p1 = 119
                continue
            if _t8 == 9:
                _p1 = 119
                continue
            _p1 = 115
        if _p1 == 115:
            A1 = 2.0*W_[oW+IWR]
            W_[oW+IWC] = W_[oW+IWC] - W_[oW+IWR]
            _r9 = range(1, N + 1)
            for J in _r9:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r9.start + len(_r9)*_r9.step
            _p1 = 119
            continue
        if _p1 == 117:
            A1 = DELTAR*W_[oW+IWR]
            W_[oW+IWC] = W_[oW+IWC] + W_[oW+IWR]
            _r10 = range(1, N + 1)
            for J in _r10:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r10.start + len(_r10)*_r10.step
            _p1 = 119
        if _p1 == 119:
            A1 = 2.0/DLTHSQ
            _t11 = NP
            if _t11 == 1:
                _p1 = 129
                continue
            if _t11 == 2:
                _p1 = 120
                continue
            if _t11 == 3:
                _p1 = 120
                continue
            if _t11 == 4:
                _p1 = 122
                continue
            if _t11 == 5:
                _p1 = 122
                continue
            _p1 = 120
        if _p1 == 120:
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+s1F] = F_[oF+I+s1F] - A1*BDC_[oBDC+I]/W_[oW+J]
            _p1 = 124
            continue
        if _p1 == 122:
            A1 = 1.0/DELTHT
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+s1F] = F_[oF+I+s1F] + A1*BDC_[oBDC+I]/W_[oW+J]
            _p1 = 124
        if _p1 == 124:
            A1 = 2.0/DLTHSQ
            _t12 = NP
            if _t12 == 1:
                _p1 = 129
                continue
            if _t12 == 2:
                _p1 = 125
                continue
            if _t12 == 3:
                _p1 = 127
                continue
            if _t12 == 4:
                _p1 = 127
                continue
            if _t12 == 5:
                _p1 = 125
                continue
            _p1 = 125
        if _p1 == 125:
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*BDD_[oBDD+I]/W_[oW+J]
            _p1 = 129
            continue
        if _p1 == 127:
            A1 = 1.0/DELTHT
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*BDD_[oBDD+I]/W_[oW+J]
            _p1 = 129
        if _p1 == 129:
            PERTRB_[oPERTRB] = 0.0
            _t13 = ELMBDA
            if _t13 < 0:
                _p1 = 139
                continue
            if _t13 == 0:
                _p1 = 131
                continue
            _p1 = 130
            continue
        if _p1 == 130:
            IERROR_[oIERROR] = 14
            _p1 = 139
            continue
        if _p1 == 131:
            _t14 = MB
            if _t14 == 1:
                _p1 = 139
                continue
            if _t14 == 2:
                _p1 = 139
                continue
            if _t14 == 3:
                _p1 = 132
                continue
            if _t14 == 4:
                _p1 = 139
                continue
            if _t14 == 5:
                _p1 = 139
                continue
            if _t14 == 6:
                _p1 = 132
                continue
            if _t14 == 7:
                _p1 = 139
                continue
            if _t14 == 8:
                _p1 = 132
                continue
            if _t14 == 9:
                _p1 = 132
                continue
            _p1 = 132
        if _p1 == 132:
            _t15 = NP
            if _t15 == 1:
                _p1 = 133
                continue
            if _t15 == 2:
                _p1 = 139
                continue
            if _t15 == 3:
                _p1 = 139
                continue
            if _t15 == 4:
                _p1 = 133
                continue
            if _t15 == 5:
                _p1 = 139
                continue
            _p1 = 133
        if _p1 == 133:
            ISW = 2
            _r16 = range(1, N + 1)
            for J in _r16:
                for I in range(1, M + 1):
                    PERTRB_[oPERTRB] = PERTRB_[oPERTRB] + F_[oF+I+J*s1F]
            else: J = _r16.start + len(_r16)*_r16.step
            A1 = N*(cos(A) - cos(B))/(2.0*sin(0.5*DELTAR))
            PERTRB_[oPERTRB] = PERTRB_[oPERTRB]/A1
            for I in range(1, M + 1):
                J = IWR + I
                A1 = PERTRB_[oPERTRB]*W_[oW+J]
                _r17 = range(1, N + 1)
                for J in _r17:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - A1
                else: J = _r17.start + len(_r17)*_r17.step
            A2 = 0.0
            A3 = 0.0
            _r18 = range(1, N + 1)
            for J in _r18:
                A2 = A2 + F_[oF+J*s1F+1]
                A3 = A3 + F_[oF+M+J*s1F]
            else: J = _r18.start + len(_r18)*_r18.step
            A2 = A2/W_[oW+IWR+1]
            A3 = A3/W_[oW+IWS]
            _p1 = 139
        if _p1 == 139:
            for I in range(1, M + 1):
                J = IWR + I
                A1 = DLTHSQ*W_[oW+J]
                W_[oW+I] = A1*W_[oW+I]
                J = IWC + I
                W_[oW+J] = A1*W_[oW+J]
                J = IWB + I
                W_[oW+J] = A1*W_[oW+J]
                _r19 = range(1, N + 1)
                for J in _r19:
                    F_[oF+I+J*s1F] = A1*F_[oF+I+J*s1F]
                else: J = _r19.start + len(_r19)*_r19.step
            LP = NBDCND
            W_[oW+1] = 0.0
            W_[oW+IWR] = 0.0
            if NBDCND != 0:
                poistg(([LP], 0), _N, ([1], 0), _M, _W, (W_, oW+IWB+1), (W_, oW+IWC+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+IWR+1))
            else:
                genbun(([LP], 0), _N, ([1], 0), _M, _W, (W_, oW+IWB+1), (W_, oW+IWC+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+IWR+1))
            W_[oW+1] = W_[oW+IWR+1] + 3*M
            if ISW != 2 or JSW != 2:
                return
            if MB == 8:
                A1 = 0.0
                _r20 = range(1, N + 1)
                for J in _r20:
                    A1 = A1 + F_[oF+M+J*s1F]
                else: J = _r20.start + len(_r20)*_r20.step
                A1 = (A1 - DLRSQ*A3/16.0)/N
                if NBDCND == 3:
                    A1 = A1 + (BDD_[oBDD+M] - BDC_[oBDC+M])/(D - C)
                A1 = BDB_[oBDB+1] - A1
            else:
                A1 = 0.0
                _r21 = range(1, N + 1)
                for J in _r21:
                    A1 = A1 + F_[oF+J*s1F+1]
                else: J = _r21.start + len(_r21)*_r21.step
                A1 = (A1 - DLRSQ*A2/16.0)/N
                if NBDCND == 3:
                    A1 = A1 + (BDD_[oBDD+1] - BDC_[oBDC+1])/(D - C)
                A1 = BDA_[oBDA+1] - A1
            for I in range(1, M + 1):
                _r22 = range(1, N + 1)
                for J in _r22:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + A1
                else: J = _r22.start + len(_r22)*_r22.step
            return
        break
