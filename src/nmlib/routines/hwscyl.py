from .genbun import genbun

def hwscyl(_A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve a standard finite difference approximation to the Helmholtz equation in cylindrical coordinates."""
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
    MP1 = NP1 = NP = MSTART = MSTOP = MUNK = NSTART = NSTOP = NUNK = ID2 = ID3 = ID4 = 0
    ID5 = ID6 = ISTART = IJ = I = J = K = L = NSP1 = NSTM1 = 0
    DELTAR = DLRBY2 = DLRSQ = DELTHT = DLTHSQ = A1 = R = A2 = S = S1 = S2 = 0.0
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
            if N <= 3:
                IERROR_[oIERROR] = 5
            if NBDCND <= -1 or NBDCND >= 5:
                IERROR_[oIERROR] = 6
            if A == 0.0 and (MBDCND == 3 or MBDCND == 4):
                IERROR_[oIERROR] = 7
            if A > 0.0 and MBDCND >= 5:
                IERROR_[oIERROR] = 8
            if A == 0.0 and ELMBDA != 0.0 and MBDCND >= 5:
                IERROR_[oIERROR] = 9
            if IDIMF < M + 1:
                IERROR_[oIERROR] = 10
            if M <= 3:
                IERROR_[oIERROR] = 12
            if IERROR_[oIERROR] != 0:
                return
            MP1 = M + 1
            DELTAR = (B - A)/M
            DLRBY2 = DELTAR/2.0
            DLRSQ = DELTAR*DELTAR
            NP1 = N + 1
            DELTHT = (D - C)/N
            DLTHSQ = DELTHT*DELTHT
            NP = NBDCND + 1
            MSTART = 2
            MSTOP = M
            _t2 = MBDCND
            if _t2 == 1:
                _p1 = 104
                continue
            if _t2 == 2:
                _p1 = 103
                continue
            if _t2 == 3:
                _p1 = 102
                continue
            if _t2 == 4:
                _p1 = 101
                continue
            if _t2 == 5:
                _p1 = 101
                continue
            if _t2 == 6:
                _p1 = 102
                continue
            _p1 = 101
        if _p1 == 101:
            MSTART = 1
            _p1 = 104
            continue
        if _p1 == 102:
            MSTART = 1
            _p1 = 103
        if _p1 == 103:
            MSTOP = MP1
            _p1 = 104
        if _p1 == 104:
            MUNK = MSTOP - MSTART + 1
            NSTART = 1
            NSTOP = N
            _t3 = NP
            if _t3 == 1:
                _p1 = 108
                continue
            if _t3 == 2:
                _p1 = 105
                continue
            if _t3 == 3:
                _p1 = 106
                continue
            if _t3 == 4:
                _p1 = 107
                continue
            if _t3 == 5:
                _p1 = 108
                continue
            _p1 = 105
        if _p1 == 105:
            NSTART = 2
            _p1 = 108
            continue
        if _p1 == 106:
            NSTART = 2
            _p1 = 107
        if _p1 == 107:
            NSTOP = NP1
            _p1 = 108
        if _p1 == 108:
            NUNK = NSTOP - NSTART + 1
            ID2 = MUNK
            ID3 = ID2 + MUNK
            ID4 = ID3 + MUNK
            ID5 = ID4 + MUNK
            ID6 = ID5 + MUNK
            ISTART = 1
            A1 = 2.0/DLRSQ
            IJ = 0
            if MBDCND == 3 or MBDCND == 4:
                IJ = 1
            if not MBDCND <= 4:
                W_[oW+1] = 0.0
                W_[oW+ID2+1] = -(2.0*A1)
                W_[oW+ID3+1] = 2.0*A1
                ISTART = 2
                IJ = 1
            for I in range(ISTART, MUNK + 1):
                R = A + (I - IJ)*DELTAR
                J = ID5 + I
                W_[oW+J] = R
                J = ID6 + I
                W_[oW+J] = 1.0/(R*R)
                W_[oW+I] = (R - DLRBY2)/(R*DLRSQ)
                J = ID3 + I
                W_[oW+J] = (R + DLRBY2)/(R*DLRSQ)
                K = ID6 + I
                J = ID2 + I
                W_[oW+J] = -A1 + ELMBDA*W_[oW+K]
            _t4 = MBDCND
            if _t4 == 1:
                _p1 = 114
                continue
            if _t4 == 2:
                _p1 = 111
                continue
            if _t4 == 3:
                _p1 = 112
                continue
            if _t4 == 4:
                _p1 = 113
                continue
            if _t4 == 5:
                _p1 = 114
                continue
            if _t4 == 6:
                _p1 = 112
                continue
            _p1 = 111
        if _p1 == 111:
            W_[oW+ID2] = A1
            _p1 = 114
            continue
        if _p1 == 112:
            W_[oW+ID2] = A1
            _p1 = 113
        if _p1 == 113:
            W_[oW+ID3+1] = A1*ISTART
            _p1 = 114
        if _p1 == 114:
            _t5 = MBDCND
            if _t5 == 1:
                _p1 = 115
                continue
            if _t5 == 2:
                _p1 = 115
                continue
            if _t5 == 3:
                _p1 = 117
                continue
            if _t5 == 4:
                _p1 = 117
                continue
            if _t5 == 5:
                _p1 = 119
                continue
            if _t5 == 6:
                _p1 = 119
                continue
            _p1 = 115
        if _p1 == 115:
            A1 = W_[oW+1]
            _r6 = range(NSTART, NSTOP + 1)
            for J in _r6:
                F_[oF+J*s1F+2] = F_[oF+J*s1F+2] - A1*F_[oF+J*s1F+1]
            else: J = _r6.start + len(_r6)*_r6.step
            _p1 = 119
            continue
        if _p1 == 117:
            A1 = 2.0*DELTAR*W_[oW+1]
            _r7 = range(NSTART, NSTOP + 1)
            for J in _r7:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + A1*BDA_[oBDA+J]
            else: J = _r7.start + len(_r7)*_r7.step
            _p1 = 119
        if _p1 == 119:
            _t8 = MBDCND
            if _t8 == 1:
                _p1 = 120
                continue
            if _t8 == 2:
                _p1 = 122
                continue
            if _t8 == 3:
                _p1 = 122
                continue
            if _t8 == 4:
                _p1 = 120
                continue
            if _t8 == 5:
                _p1 = 120
                continue
            if _t8 == 6:
                _p1 = 122
                continue
            _p1 = 120
        if _p1 == 120:
            A1 = W_[oW+ID4]
            _r9 = range(NSTART, NSTOP + 1)
            for J in _r9:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*F_[oF+MP1+J*s1F]
            else: J = _r9.start + len(_r9)*_r9.step
            _p1 = 124
            continue
        if _p1 == 122:
            A1 = 2.0*DELTAR*W_[oW+ID4]
            _r10 = range(NSTART, NSTOP + 1)
            for J in _r10:
                F_[oF+MP1+J*s1F] = F_[oF+MP1+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r10.start + len(_r10)*_r10.step
            _p1 = 124
        if _p1 == 124:
            A1 = 1.0/DLTHSQ
            L = ID5 - MSTART + 1
            _t11 = NP
            if _t11 == 1:
                _p1 = 134
                continue
            if _t11 == 2:
                _p1 = 125
                continue
            if _t11 == 3:
                _p1 = 125
                continue
            if _t11 == 4:
                _p1 = 127
                continue
            if _t11 == 5:
                _p1 = 127
                continue
            _p1 = 125
        if _p1 == 125:
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+2*s1F] = F_[oF+I+2*s1F] - A1*F_[oF+I+s1F]
            _p1 = 129
            continue
        if _p1 == 127:
            A1 = 2.0/DELTHT
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] + A1*BDC_[oBDC+I]
            _p1 = 129
        if _p1 == 129:
            A1 = 1.0/DLTHSQ
            _t12 = NP
            if _t12 == 1:
                _p1 = 134
                continue
            if _t12 == 2:
                _p1 = 130
                continue
            if _t12 == 3:
                _p1 = 132
                continue
            if _t12 == 4:
                _p1 = 132
                continue
            if _t12 == 5:
                _p1 = 130
                continue
            _p1 = 130
        if _p1 == 130:
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*F_[oF+I+NP1*s1F]
            _p1 = 134
            continue
        if _p1 == 132:
            A1 = 2.0/DELTHT
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+NP1*s1F] = F_[oF+I+NP1*s1F] - A1*BDD_[oBDD+I]
            _p1 = 134
        if _p1 == 134:
            PERTRB_[oPERTRB] = 0.0
            _t13 = ELMBDA
            if _t13 < 0:
                _p1 = 146
                continue
            if _t13 == 0:
                _p1 = 136
                continue
            _p1 = 135
            continue
        if _p1 == 135:
            IERROR_[oIERROR] = 11
            _p1 = 146
            continue
        if _p1 == 136:
            W_[oW+ID5+1] = 0.5*(W_[oW+ID5+2] - DLRBY2)
            _t14 = MBDCND
            if _t14 == 1:
                _p1 = 146
                continue
            if _t14 == 2:
                _p1 = 146
                continue
            if _t14 == 3:
                _p1 = 138
                continue
            if _t14 == 4:
                _p1 = 146
                continue
            if _t14 == 5:
                _p1 = 146
                continue
            if _t14 == 6:
                _p1 = 137
                continue
            _p1 = 137
        if _p1 == 137:
            W_[oW+ID5+1] = 0.5*W_[oW+ID5+1]
            _p1 = 138
        if _p1 == 138:
            _t15 = NP
            if _t15 == 1:
                _p1 = 140
                continue
            if _t15 == 2:
                _p1 = 146
                continue
            if _t15 == 3:
                _p1 = 146
                continue
            if _t15 == 4:
                _p1 = 139
                continue
            if _t15 == 5:
                _p1 = 146
                continue
            _p1 = 139
        if _p1 == 139:
            A2 = 2.0
            _p1 = 141
            continue
        if _p1 == 140:
            A2 = 1.0
            _p1 = 141
        if _p1 == 141:
            K = ID5 + MUNK
            W_[oW+K] = 0.5*(W_[oW+K-1] + DLRBY2)
            S = 0.0
            for I in range(MSTART, MSTOP + 1):
                S1 = 0.0
                NSP1 = NSTART + 1
                NSTM1 = NSTOP - 1
                _r16 = range(NSP1, NSTM1 + 1)
                for J in _r16:
                    S1 = S1 + F_[oF+I+J*s1F]
                else: J = _r16.start + len(_r16)*_r16.step
                K = I + L
                S = S + (A2*S1 + F_[oF+I+NSTART*s1F] + F_[oF+I+NSTOP*s1F])*W_[oW+K]
            S2 = M*A + (0.75 + (M - 1)*(M + 1))*DLRBY2
            if MBDCND == 3:
                S2 = S2 + 0.25*DLRBY2
            S1 = (2.0 + A2*(NUNK - 2))*S2
            PERTRB_[oPERTRB] = S/S1
            for I in range(MSTART, MSTOP + 1):
                _r17 = range(NSTART, NSTOP + 1)
                for J in _r17:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - PERTRB_[oPERTRB]
                else: J = _r17.start + len(_r17)*_r17.step
            _p1 = 146
        if _p1 == 146:
            for I in range(MSTART, MSTOP + 1):
                K = I - MSTART + 1
                W_[oW+K] = W_[oW+K]*DLTHSQ
                J = ID2 + K
                W_[oW+J] = W_[oW+J]*DLTHSQ
                J = ID3 + K
                W_[oW+J] = W_[oW+J]*DLTHSQ
                _r18 = range(NSTART, NSTOP + 1)
                for J in _r18:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F]*DLTHSQ
                else: J = _r18.start + len(_r18)*_r18.step
            W_[oW+1] = 0.0
            W_[oW+ID4] = 0.0
            genbun(_NBDCND, ([NUNK], 0), ([1], 0), ([MUNK], 0), (W_, oW+1), (W_, oW+ID2+1), (W_, oW+ID3+1), _IDIMF, (F_, oF+MSTART+NSTART*s1F), (IERR1_, 0), (W_, oW+ID4+1))
            W_[oW+1] = W_[oW+ID4+1] + 3*MUNK
            if NBDCND != 0:
                return
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+NP1*s1F] = F_[oF+I+s1F]
            return
        break
