from .genbun import genbun
from .poistg import poistg

def hstcyl(_A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve the standard five-point finite difference approximation on a staggered grid to the modified Helmholtz equation in cylindrical coordinates."""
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
    DELTAR = DLRSQ = DELTHT = DLTHSQ = A1 = 0.0
    NP = IWB = IWC = IWR = I = J = K = LP = 0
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
            if A == 0.0 and MBDCND != 5 and MBDCND != 6:
                IERROR_[oIERROR] = 7
            if A > 0.0 and MBDCND >= 5:
                IERROR_[oIERROR] = 8
            if IDIMF < M:
                IERROR_[oIERROR] = 10
            if M <= 2:
                IERROR_[oIERROR] = 9
            if A == 0.0 and MBDCND >= 5 and ELMBDA != 0.0:
                IERROR_[oIERROR] = 12
            if IERROR_[oIERROR] != 0:
                return
            DELTAR = (B - A)/M
            DLRSQ = DELTAR*DELTAR
            DELTHT = (D - C)/N
            DLTHSQ = DELTHT*DELTHT
            NP = NBDCND + 1
            IWB = M
            IWC = IWB + M
            IWR = IWC + M
            for I in range(1, M + 1):
                J = IWR + I
                W_[oW+J] = A + (I - 0.5)*DELTAR
                W_[oW+I] = (A + (I - 1)*DELTAR)/(DLRSQ*W_[oW+J])
                K = IWC + I
                W_[oW+K] = (A + I*DELTAR)/(DLRSQ*W_[oW+J])
                K = IWB + I
                W_[oW+K] = ELMBDA/W_[oW+J]**2 - 2.0/DLRSQ
            _t2 = MBDCND
            if _t2 == 1:
                _p1 = 102
                continue
            if _t2 == 2:
                _p1 = 102
                continue
            if _t2 == 3:
                _p1 = 104
                continue
            if _t2 == 4:
                _p1 = 104
                continue
            if _t2 == 5:
                _p1 = 106
                continue
            if _t2 == 6:
                _p1 = 106
                continue
            _p1 = 102
        if _p1 == 102:
            A1 = 2.0*W_[oW+1]
            W_[oW+IWB+1] = W_[oW+IWB+1] - W_[oW+1]
            _r3 = range(1, N + 1)
            for J in _r3:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] - A1*BDA_[oBDA+J]
            else: J = _r3.start + len(_r3)*_r3.step
            _p1 = 106
            continue
        if _p1 == 104:
            A1 = DELTAR*W_[oW+1]
            W_[oW+IWB+1] = W_[oW+IWB+1] + W_[oW+1]
            _r4 = range(1, N + 1)
            for J in _r4:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + A1*BDA_[oBDA+J]
            else: J = _r4.start + len(_r4)*_r4.step
            _p1 = 106
        if _p1 == 106:
            _t5 = MBDCND
            if _t5 == 1:
                _p1 = 107
                continue
            if _t5 == 2:
                _p1 = 109
                continue
            if _t5 == 3:
                _p1 = 109
                continue
            if _t5 == 4:
                _p1 = 107
                continue
            if _t5 == 5:
                _p1 = 107
                continue
            if _t5 == 6:
                _p1 = 109
                continue
            _p1 = 107
        if _p1 == 107:
            W_[oW+IWC] = W_[oW+IWC] - W_[oW+IWR]
            A1 = 2.0*W_[oW+IWR]
            _r6 = range(1, N + 1)
            for J in _r6:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r6.start + len(_r6)*_r6.step
            _p1 = 111
            continue
        if _p1 == 109:
            W_[oW+IWC] = W_[oW+IWC] + W_[oW+IWR]
            A1 = DELTAR*W_[oW+IWR]
            _r7 = range(1, N + 1)
            for J in _r7:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r7.start + len(_r7)*_r7.step
            _p1 = 111
        if _p1 == 111:
            A1 = 2.0/DLTHSQ
            _t8 = NP
            if _t8 == 1:
                _p1 = 121
                continue
            if _t8 == 2:
                _p1 = 112
                continue
            if _t8 == 3:
                _p1 = 112
                continue
            if _t8 == 4:
                _p1 = 114
                continue
            if _t8 == 5:
                _p1 = 114
                continue
            _p1 = 112
        if _p1 == 112:
            for I in range(1, M + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] - A1*BDC_[oBDC+I]
            _p1 = 116
            continue
        if _p1 == 114:
            A1 = 1.0/DELTHT
            for I in range(1, M + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] + A1*BDC_[oBDC+I]
            _p1 = 116
        if _p1 == 116:
            A1 = 2.0/DLTHSQ
            _t9 = NP
            if _t9 == 1:
                _p1 = 121
                continue
            if _t9 == 2:
                _p1 = 117
                continue
            if _t9 == 3:
                _p1 = 119
                continue
            if _t9 == 4:
                _p1 = 119
                continue
            if _t9 == 5:
                _p1 = 117
                continue
            _p1 = 117
        if _p1 == 117:
            for I in range(1, M + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*BDD_[oBDD+I]
            _p1 = 121
            continue
        if _p1 == 119:
            A1 = 1.0/DELTHT
            for I in range(1, M + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*BDD_[oBDD+I]
            _p1 = 121
        if _p1 == 121:
            PERTRB_[oPERTRB] = 0.0
            _t10 = ELMBDA
            if _t10 < 0:
                _p1 = 130
                continue
            if _t10 == 0:
                _p1 = 123
                continue
            _p1 = 122
            continue
        if _p1 == 122:
            IERROR_[oIERROR] = 11
            _p1 = 130
            continue
        if _p1 == 123:
            _t11 = MBDCND
            if _t11 == 1:
                _p1 = 130
                continue
            if _t11 == 2:
                _p1 = 130
                continue
            if _t11 == 3:
                _p1 = 124
                continue
            if _t11 == 4:
                _p1 = 130
                continue
            if _t11 == 5:
                _p1 = 130
                continue
            if _t11 == 6:
                _p1 = 124
                continue
            _p1 = 124
        if _p1 == 124:
            _t12 = NP
            if _t12 == 1:
                _p1 = 125
                continue
            if _t12 == 2:
                _p1 = 130
                continue
            if _t12 == 3:
                _p1 = 130
                continue
            if _t12 == 4:
                _p1 = 125
                continue
            if _t12 == 5:
                _p1 = 130
                continue
            _p1 = 125
        if _p1 == 125:
            for I in range(1, M + 1):
                A1 = 0.0
                _r13 = range(1, N + 1)
                for J in _r13:
                    A1 = A1 + F_[oF+I+J*s1F]
                else: J = _r13.start + len(_r13)*_r13.step
                J = IWR + I
                PERTRB_[oPERTRB] = PERTRB_[oPERTRB] + A1*W_[oW+J]
            PERTRB_[oPERTRB] = PERTRB_[oPERTRB]/(M*N*0.5*(A + B))
            for I in range(1, M + 1):
                _r14 = range(1, N + 1)
                for J in _r14:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - PERTRB_[oPERTRB]
                else: J = _r14.start + len(_r14)*_r14.step
            _p1 = 130
        if _p1 == 130:
            for I in range(1, M + 1):
                W_[oW+I] = W_[oW+I]*DLTHSQ
                J = IWC + I
                W_[oW+J] = W_[oW+J]*DLTHSQ
                J = IWB + I
                W_[oW+J] = W_[oW+J]*DLTHSQ
                _r15 = range(1, N + 1)
                for J in _r15:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F]*DLTHSQ
                else: J = _r15.start + len(_r15)*_r15.step
            LP = NBDCND
            W_[oW+1] = 0.0
            W_[oW+IWR] = 0.0
            if NBDCND == 0:
                genbun(([LP], 0), _N, ([1], 0), _M, _W, (W_, oW+IWB+1), (W_, oW+IWC+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+IWR+1))
                W_[oW+1] = W_[oW+IWR+1] + 3*M
                return
            poistg(([LP], 0), _N, ([1], 0), _M, _W, (W_, oW+IWB+1), (W_, oW+IWC+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+IWR+1))
            W_[oW+1] = W_[oW+IWR+1] + 3*M
            return
        break
