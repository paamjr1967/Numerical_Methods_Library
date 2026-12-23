from .genbun import genbun
from .poistg import poistg

def hstplr(_A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve the standard five-point finite difference approximation on a staggered grid to the Helmholtz equation in polar coordinates."""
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
    DELTAR = DLRSQ = DELTHT = DLTHSQ = A1 = A2 = 0.0
    NP = ISW = MB = IWB = IWC = IWR = I = J = K = LP = 0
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
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if A < 0.0:
                IERROR_[oIERROR] = 1
            if A >= B:
                IERROR_[oIERROR] = 2
            if MBDCND <= 0 or MBDCND >= 7:
                IERROR_[oIERROR] = 3
            if C >= D:
                IERROR_[oIERROR] = 4
            if N <= 2:
                IERROR_[oIERROR] = 5
            if NBDCND < 0 or NBDCND >= 5:
                IERROR_[oIERROR] = 6
            if A == 0.0 and (MBDCND == 3 or MBDCND == 4):
                IERROR_[oIERROR] = 7
            if A > 0.0 and MBDCND >= 5:
                IERROR_[oIERROR] = 8
            if MBDCND >= 5 and NBDCND != 0 and NBDCND != 3:
                IERROR_[oIERROR] = 9
            if IDIMF < M:
                IERROR_[oIERROR] = 10
            if M <= 2:
                IERROR_[oIERROR] = 12
            if IERROR_[oIERROR] != 0:
                return
            DELTAR = (B - A)/M
            DLRSQ = DELTAR*DELTAR
            DELTHT = (D - C)/N
            DLTHSQ = DELTHT*DELTHT
            NP = NBDCND + 1
            ISW = 1
            MB = MBDCND
            if A == 0.0 and MBDCND == 2:
                MB = 6
            IWB = M
            IWC = IWB + M
            IWR = IWC + M
            for I in range(1, M + 1):
                J = IWR + I
                W_[oW+J] = A + (I - 0.5)*DELTAR
                W_[oW+I] = (A + (I - 1)*DELTAR)/DLRSQ
                K = IWC + I
                W_[oW+K] = (A + I*DELTAR)/DLRSQ
                K = IWB + I
                W_[oW+K] = (ELMBDA - 2.0/DLRSQ)*W_[oW+J]
            for I in range(1, M + 1):
                J = IWR + I
                A1 = W_[oW+J]
                _r2 = range(1, N + 1)
                for J in _r2:
                    F_[oF+I+J*s1F] = A1*F_[oF+I+J*s1F]
                else: J = _r2.start + len(_r2)*_r2.step
            _t3 = MB
            if _t3 == 1:
                _p1 = 104
                continue
            if _t3 == 2:
                _p1 = 104
                continue
            if _t3 == 3:
                _p1 = 106
                continue
            if _t3 == 4:
                _p1 = 106
                continue
            if _t3 == 5:
                _p1 = 108
                continue
            if _t3 == 6:
                _p1 = 108
                continue
            _p1 = 104
        if _p1 == 104:
            A1 = 2.0*W_[oW+1]
            W_[oW+IWB+1] = W_[oW+IWB+1] - W_[oW+1]
            _r4 = range(1, N + 1)
            for J in _r4:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] - A1*BDA_[oBDA+J]
            else: J = _r4.start + len(_r4)*_r4.step
            _p1 = 108
            continue
        if _p1 == 106:
            A1 = DELTAR*W_[oW+1]
            W_[oW+IWB+1] = W_[oW+IWB+1] + W_[oW+1]
            _r5 = range(1, N + 1)
            for J in _r5:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + A1*BDA_[oBDA+J]
            else: J = _r5.start + len(_r5)*_r5.step
            _p1 = 108
        if _p1 == 108:
            _t6 = MB
            if _t6 == 1:
                _p1 = 109
                continue
            if _t6 == 2:
                _p1 = 111
                continue
            if _t6 == 3:
                _p1 = 111
                continue
            if _t6 == 4:
                _p1 = 109
                continue
            if _t6 == 5:
                _p1 = 109
                continue
            if _t6 == 6:
                _p1 = 111
                continue
            _p1 = 109
        if _p1 == 109:
            A1 = 2.0*W_[oW+IWR]
            W_[oW+IWC] = W_[oW+IWC] - W_[oW+IWR]
            _r7 = range(1, N + 1)
            for J in _r7:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r7.start + len(_r7)*_r7.step
            _p1 = 113
            continue
        if _p1 == 111:
            A1 = DELTAR*W_[oW+IWR]
            W_[oW+IWC] = W_[oW+IWC] + W_[oW+IWR]
            _r8 = range(1, N + 1)
            for J in _r8:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r8.start + len(_r8)*_r8.step
            _p1 = 113
        if _p1 == 113:
            A1 = 2.0/DLTHSQ
            _t9 = NP
            if _t9 == 1:
                _p1 = 123
                continue
            if _t9 == 2:
                _p1 = 114
                continue
            if _t9 == 3:
                _p1 = 114
                continue
            if _t9 == 4:
                _p1 = 116
                continue
            if _t9 == 5:
                _p1 = 116
                continue
            _p1 = 114
        if _p1 == 114:
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+s1F] = F_[oF+I+s1F] - A1*BDC_[oBDC+I]/W_[oW+J]
            _p1 = 118
            continue
        if _p1 == 116:
            A1 = 1.0/DELTHT
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+s1F] = F_[oF+I+s1F] + A1*BDC_[oBDC+I]/W_[oW+J]
            _p1 = 118
        if _p1 == 118:
            A1 = 2.0/DLTHSQ
            _t10 = NP
            if _t10 == 1:
                _p1 = 123
                continue
            if _t10 == 2:
                _p1 = 119
                continue
            if _t10 == 3:
                _p1 = 121
                continue
            if _t10 == 4:
                _p1 = 121
                continue
            if _t10 == 5:
                _p1 = 119
                continue
            _p1 = 119
        if _p1 == 119:
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*BDD_[oBDD+I]/W_[oW+J]
            _p1 = 123
            continue
        if _p1 == 121:
            A1 = 1.0/DELTHT
            for I in range(1, M + 1):
                J = IWR + I
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*BDD_[oBDD+I]/W_[oW+J]
            _p1 = 123
        if _p1 == 123:
            PERTRB_[oPERTRB] = 0.0
            _t11 = ELMBDA
            if _t11 < 0:
                _p1 = 133
                continue
            if _t11 == 0:
                _p1 = 125
                continue
            _p1 = 124
            continue
        if _p1 == 124:
            IERROR_[oIERROR] = 11
            _p1 = 133
            continue
        if _p1 == 125:
            _t12 = MB
            if _t12 == 1:
                _p1 = 133
                continue
            if _t12 == 2:
                _p1 = 133
                continue
            if _t12 == 3:
                _p1 = 126
                continue
            if _t12 == 4:
                _p1 = 133
                continue
            if _t12 == 5:
                _p1 = 133
                continue
            if _t12 == 6:
                _p1 = 126
                continue
            _p1 = 126
        if _p1 == 126:
            _t13 = NP
            if _t13 == 1:
                _p1 = 127
                continue
            if _t13 == 2:
                _p1 = 133
                continue
            if _t13 == 3:
                _p1 = 133
                continue
            if _t13 == 4:
                _p1 = 127
                continue
            if _t13 == 5:
                _p1 = 133
                continue
            _p1 = 127
        if _p1 == 127:
            ISW = 2
            _r14 = range(1, N + 1)
            for J in _r14:
                for I in range(1, M + 1):
                    PERTRB_[oPERTRB] = PERTRB_[oPERTRB] + F_[oF+I+J*s1F]
            else: J = _r14.start + len(_r14)*_r14.step
            PERTRB_[oPERTRB] = PERTRB_[oPERTRB]/(M*N*0.5*(A + B))
            for I in range(1, M + 1):
                J = IWR + I
                A1 = PERTRB_[oPERTRB]*W_[oW+J]
                _r15 = range(1, N + 1)
                for J in _r15:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - A1
                else: J = _r15.start + len(_r15)*_r15.step
            A2 = 0.0
            _r16 = range(1, N + 1)
            for J in _r16:
                A2 = A2 + F_[oF+J*s1F+1]
            else: J = _r16.start + len(_r16)*_r16.step
            A2 = A2/W_[oW+IWR+1]
            _p1 = 133
        if _p1 == 133:
            for I in range(1, M + 1):
                J = IWR + I
                A1 = DLTHSQ*W_[oW+J]
                W_[oW+I] = A1*W_[oW+I]
                J = IWC + I
                W_[oW+J] = A1*W_[oW+J]
                J = IWB + I
                W_[oW+J] = A1*W_[oW+J]
                _r17 = range(1, N + 1)
                for J in _r17:
                    F_[oF+I+J*s1F] = A1*F_[oF+I+J*s1F]
                else: J = _r17.start + len(_r17)*_r17.step
            LP = NBDCND
            W_[oW+1] = 0.0
            W_[oW+IWR] = 0.0
            if LP != 0:
                poistg(([LP], 0), _N, ([1], 0), _M, _W, (W_, oW+IWB+1), (W_, oW+IWC+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+IWR+1))
            else:
                genbun(([LP], 0), _N, ([1], 0), _M, _W, (W_, oW+IWB+1), (W_, oW+IWC+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+IWR+1))
            W_[oW+1] = W_[oW+IWR+1] + 3*M
            if A != 0.0 or MBDCND != 2 or ISW != 2:
                return
            A1 = 0.0
            _r18 = range(1, N + 1)
            for J in _r18:
                A1 = A1 + F_[oF+J*s1F+1]
            else: J = _r18.start + len(_r18)*_r18.step
            A1 = (A1 - DLRSQ*A2/16.0)/N
            if NBDCND == 3:
                A1 = A1 + (BDD_[oBDD+1] - BDC_[oBDC+1])/(D - C)
            A1 = BDA_[oBDA+1] - A1
            for I in range(1, M + 1):
                _r19 = range(1, N + 1)
                for J in _r19:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + A1
                else: J = _r19.start + len(_r19)*_r19.step
            return
        break
