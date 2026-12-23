from .genbun import genbun

def hwsplr(_A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve a finite difference approximation to the Helmholtz equation in polar coordinates."""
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
    ID5 = ID6 = IJ = I = J = L = LP = K = IWSTOR = IP = 0
    DELTAR = DLRBY2 = DLRSQ = DELTHT = DLTHSQ = A1 = R = S2 = A2 = S = S1 = YPOLE = 0.0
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
            if MBDCND >= 5 and NBDCND != 0 and NBDCND != 3:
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
            MSTOP = MP1
            _t2 = MBDCND
            if _t2 == 1:
                _p1 = 101
                continue
            if _t2 == 2:
                _p1 = 105
                continue
            if _t2 == 3:
                _p1 = 102
                continue
            if _t2 == 4:
                _p1 = 103
                continue
            if _t2 == 5:
                _p1 = 104
                continue
            if _t2 == 6:
                _p1 = 105
                continue
            _p1 = 101
        if _p1 == 101:
            MSTOP = M
            _p1 = 105
            continue
        if _p1 == 102:
            MSTART = 1
            _p1 = 105
            continue
        if _p1 == 103:
            MSTART = 1
            _p1 = 104
        if _p1 == 104:
            MSTOP = M
            _p1 = 105
        if _p1 == 105:
            MUNK = MSTOP - MSTART + 1
            NSTART = 1
            NSTOP = N
            _t3 = NP
            if _t3 == 1:
                _p1 = 109
                continue
            if _t3 == 2:
                _p1 = 106
                continue
            if _t3 == 3:
                _p1 = 107
                continue
            if _t3 == 4:
                _p1 = 108
                continue
            if _t3 == 5:
                _p1 = 109
                continue
            _p1 = 106
        if _p1 == 106:
            NSTART = 2
            _p1 = 109
            continue
        if _p1 == 107:
            NSTART = 2
            _p1 = 108
        if _p1 == 108:
            NSTOP = NP1
            _p1 = 109
        if _p1 == 109:
            NUNK = NSTOP - NSTART + 1
            ID2 = MUNK
            ID3 = ID2 + MUNK
            ID4 = ID3 + MUNK
            ID5 = ID4 + MUNK
            ID6 = ID5 + MUNK
            A1 = 2.0/DLRSQ
            IJ = 0
            if MBDCND == 3 or MBDCND == 4:
                IJ = 1
            _r4 = range(1, MUNK + 1)
            for I in _r4:
                R = A + (I - IJ)*DELTAR
                J = ID5 + I
                W_[oW+J] = R
                J = ID6 + I
                W_[oW+J] = 1.0/(R*R)
                W_[oW+I] = (R - DLRBY2)/(R*DLRSQ)
                J = ID3 + I
                W_[oW+J] = (R + DLRBY2)/(R*DLRSQ)
                J = ID2 + I
                W_[oW+J] = -A1 + ELMBDA
            else: I = _r4.start + len(_r4)*_r4.step
            _t5 = MBDCND
            if _t5 == 1:
                _p1 = 114
                continue
            if _t5 == 2:
                _p1 = 111
                continue
            if _t5 == 3:
                _p1 = 112
                continue
            if _t5 == 4:
                _p1 = 113
                continue
            if _t5 == 5:
                _p1 = 114
                continue
            if _t5 == 6:
                _p1 = 111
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
            W_[oW+ID3+1] = A1
            _p1 = 114
        if _p1 == 114:
            _t6 = MBDCND
            if _t6 == 1:
                _p1 = 115
                continue
            if _t6 == 2:
                _p1 = 115
                continue
            if _t6 == 3:
                _p1 = 117
                continue
            if _t6 == 4:
                _p1 = 117
                continue
            if _t6 == 5:
                _p1 = 119
                continue
            if _t6 == 6:
                _p1 = 119
                continue
            _p1 = 115
        if _p1 == 115:
            A1 = W_[oW+1]
            _r7 = range(NSTART, NSTOP + 1)
            for J in _r7:
                F_[oF+J*s1F+2] = F_[oF+J*s1F+2] - A1*F_[oF+J*s1F+1]
            else: J = _r7.start + len(_r7)*_r7.step
            _p1 = 119
            continue
        if _p1 == 117:
            A1 = 2.0*DELTAR*W_[oW+1]
            _r8 = range(NSTART, NSTOP + 1)
            for J in _r8:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + A1*BDA_[oBDA+J]
            else: J = _r8.start + len(_r8)*_r8.step
            _p1 = 119
        if _p1 == 119:
            _t9 = MBDCND
            if _t9 == 1:
                _p1 = 120
                continue
            if _t9 == 2:
                _p1 = 122
                continue
            if _t9 == 3:
                _p1 = 122
                continue
            if _t9 == 4:
                _p1 = 120
                continue
            if _t9 == 5:
                _p1 = 120
                continue
            if _t9 == 6:
                _p1 = 122
                continue
            _p1 = 120
        if _p1 == 120:
            A1 = W_[oW+ID4]
            _r10 = range(NSTART, NSTOP + 1)
            for J in _r10:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - A1*F_[oF+MP1+J*s1F]
            else: J = _r10.start + len(_r10)*_r10.step
            _p1 = 124
            continue
        if _p1 == 122:
            A1 = 2.0*DELTAR*W_[oW+ID4]
            _r11 = range(NSTART, NSTOP + 1)
            for J in _r11:
                F_[oF+MP1+J*s1F] = F_[oF+MP1+J*s1F] - A1*BDB_[oBDB+J]
            else: J = _r11.start + len(_r11)*_r11.step
            _p1 = 124
        if _p1 == 124:
            A1 = 1.0/DLTHSQ
            L = ID5 - MSTART + 1
            LP = ID6 - MSTART + 1
            _t12 = NP
            if _t12 == 1:
                _p1 = 134
                continue
            if _t12 == 2:
                _p1 = 125
                continue
            if _t12 == 3:
                _p1 = 125
                continue
            if _t12 == 4:
                _p1 = 127
                continue
            if _t12 == 5:
                _p1 = 127
                continue
            _p1 = 125
        if _p1 == 125:
            _r13 = range(MSTART, MSTOP + 1)
            for I in _r13:
                J = I + LP
                F_[oF+I+2*s1F] = F_[oF+I+2*s1F] - A1*W_[oW+J]*F_[oF+I+s1F]
            else: I = _r13.start + len(_r13)*_r13.step
            _p1 = 129
            continue
        if _p1 == 127:
            A1 = 2.0/DELTHT
            _r14 = range(MSTART, MSTOP + 1)
            for I in _r14:
                J = I + LP
                F_[oF+I+s1F] = F_[oF+I+s1F] + A1*W_[oW+J]*BDC_[oBDC+I]
            else: I = _r14.start + len(_r14)*_r14.step
            _p1 = 129
        if _p1 == 129:
            A1 = 1.0/DLTHSQ
            _t15 = NP
            if _t15 == 1:
                _p1 = 134
                continue
            if _t15 == 2:
                _p1 = 130
                continue
            if _t15 == 3:
                _p1 = 132
                continue
            if _t15 == 4:
                _p1 = 132
                continue
            if _t15 == 5:
                _p1 = 130
                continue
            _p1 = 130
        if _p1 == 130:
            _r16 = range(MSTART, MSTOP + 1)
            for I in _r16:
                J = I + LP
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - A1*W_[oW+J]*F_[oF+I+NP1*s1F]
            else: I = _r16.start + len(_r16)*_r16.step
            _p1 = 134
            continue
        if _p1 == 132:
            A1 = 2.0/DELTHT
            _r17 = range(MSTART, MSTOP + 1)
            for I in _r17:
                J = I + LP
                F_[oF+I+NP1*s1F] = F_[oF+I+NP1*s1F] - A1*W_[oW+J]*BDD_[oBDD+I]
            else: I = _r17.start + len(_r17)*_r17.step
            _p1 = 134
        if _p1 == 134:
            if MBDCND >= 5 and NBDCND == 3:
                F_[oF+s1F+1] = F_[oF+s1F+1] - (BDD_[oBDD+2] - BDC_[oBDC+2])*4.0/(N*DELTHT*DLRSQ)
            PERTRB_[oPERTRB] = 0.0
            _t18 = ELMBDA
            if _t18 < 0:
                _p1 = 144
                continue
            if _t18 == 0:
                _p1 = 136
                continue
            _p1 = 135
            continue
        if _p1 == 135:
            IERROR_[oIERROR] = 11
            _p1 = 144
            continue
        if _p1 == 136:
            if not (NBDCND != 0 and NBDCND != 3):
                _p19 = 0
                while True:
                    if _p19 == 0:
                        S2 = 0.0
                        _t20 = MBDCND
                        if _t20 == 1:
                            _p1 = 144
                            _j = 144
                            break
                        if _t20 == 2:
                            _p1 = 144
                            _j = 144
                            break
                        if _t20 == 3:
                            _p19 = 137
                            continue
                        if _t20 == 4:
                            _p1 = 144
                            _j = 144
                            break
                        if _t20 == 5:
                            _p1 = 144
                            _j = 144
                            break
                        if _t20 == 6:
                            _p19 = 138
                            continue
                        _p19 = 137
                    if _p19 == 137:
                        W_[oW+ID5+1] = 0.5*(W_[oW+ID5+2] - DLRBY2)
                        S2 = 0.25*DELTAR
                        _p19 = 138
                    if _p19 == 138:
                        A2 = 2.0
                        if NBDCND == 0:
                            A2 = 1.0
                        J = ID5 + MUNK
                        W_[oW+J] = 0.5*(W_[oW+J-1] + DLRBY2)
                        S = 0.0
                        _r21 = range(MSTART, MSTOP + 1)
                        for I in _r21:
                            S1 = 0.0
                            IJ = NSTART + 1
                            K = NSTOP - 1
                            _r22 = range(IJ, K + 1)
                            for J in _r22:
                                S1 = S1 + F_[oF+I+J*s1F]
                            else: J = _r22.start + len(_r22)*_r22.step
                            J = I + L
                            S = S + (A2*S1 + F_[oF+I+NSTART*s1F] + F_[oF+I+NSTOP*s1F])*W_[oW+J]
                        else: I = _r21.start + len(_r21)*_r21.step
                        S2 = M*A + DELTAR*((M - 1)*(M + 1)*0.5 + 0.25) + S2
                        S1 = (2.0 + A2*(NUNK - 2))*S2
                        if MBDCND != 3:
                            S2 = N*A2*DELTAR/8.0
                            S = S + F_[oF+s1F+1]*S2
                            S1 = S1 + S2
                        PERTRB_[oPERTRB] = S/S1
                        _r23 = range(MSTART, MSTOP + 1)
                        for I in _r23:
                            _r24 = range(NSTART, NSTOP + 1)
                            for J in _r24:
                                F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - PERTRB_[oPERTRB]
                            else: J = _r24.start + len(_r24)*_r24.step
                        else: I = _r23.start + len(_r23)*_r23.step
                    break
                if _j:
                    _j = 0; continue
            _p1 = 144
        if _p1 == 144:
            _r25 = range(MSTART, MSTOP + 1)
            for I in _r25:
                K = I - MSTART + 1
                J = I + LP
                A1 = DLTHSQ/W_[oW+J]
                W_[oW+K] = A1*W_[oW+K]
                J = ID2 + K
                W_[oW+J] = A1*W_[oW+J]
                J = ID3 + K
                W_[oW+J] = A1*W_[oW+J]
                _r26 = range(NSTART, NSTOP + 1)
                for J in _r26:
                    F_[oF+I+J*s1F] = A1*F_[oF+I+J*s1F]
                else: J = _r26.start + len(_r26)*_r26.step
            else: I = _r25.start + len(_r25)*_r25.step
            W_[oW+1] = 0.0
            W_[oW+ID4] = 0.0
            genbun(_NBDCND, ([NUNK], 0), ([1], 0), ([MUNK], 0), (W_, oW+1), (W_, oW+ID2+1), (W_, oW+ID3+1), _IDIMF, (F_, oF+MSTART+NSTART*s1F), (IERR1_, 0), (W_, oW+ID4+1))
            IWSTOR = int(W_[oW+ID4+1] + 3*MUNK)
            _t27 = MBDCND
            if _t27 == 1:
                _p1 = 157
                continue
            if _t27 == 2:
                _p1 = 157
                continue
            if _t27 == 3:
                _p1 = 157
                continue
            if _t27 == 4:
                _p1 = 157
                continue
            if _t27 == 5:
                _p1 = 148
                continue
            if _t27 == 6:
                _p1 = 147
                continue
            _p1 = 147
        if _p1 == 147:
            if ELMBDA == 0.0:
                YPOLE = 0.0
                _p1 = 155
                continue
            _p1 = 148
        if _p1 == 148:
            J = ID5 + MUNK
            W_[oW+J] = W_[oW+ID2]/W_[oW+ID3]
            for IP in range(3, MUNK + 1):
                I = MUNK - IP + 2
                J = ID5 + I
                LP = ID2 + I
                K = ID3 + I
                W_[oW+J] = W_[oW+I]/(W_[oW+LP] - W_[oW+K]*W_[oW+J+1])
            W_[oW+ID5+1] = -(0.5*DLTHSQ/(W_[oW+ID2+1] - W_[oW+ID3+1]*W_[oW+ID5+2]))
            _r28 = range(2, MUNK + 1)
            for I in _r28:
                J = ID5 + I
                W_[oW+J] = -(W_[oW+J]*W_[oW+J-1])
            else: I = _r28.start + len(_r28)*_r28.step
            S = 0.0
            _r29 = range(NSTART, NSTOP + 1)
            for J in _r29:
                S = S + F_[oF+J*s1F+2]
            else: J = _r29.start + len(_r29)*_r29.step
            A2 = float(NUNK)
            if NBDCND != 0:
                S = S - 0.5*(F_[oF+NSTART*s1F+2] + F_[oF+NSTOP*s1F+2])
                A2 = A2 - 1.0
            YPOLE = (0.25*DLRSQ*F_[oF+s1F+1] - S/A2)/(W_[oW+ID5+1] - 1.0 + ELMBDA*DLRSQ*0.25)
            _r30 = range(MSTART, MSTOP + 1)
            for I in _r30:
                K = L + I
                _r31 = range(NSTART, NSTOP + 1)
                for J in _r31:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + YPOLE*W_[oW+K]
                else: J = _r31.start + len(_r31)*_r31.step
            else: I = _r30.start + len(_r30)*_r30.step
            _p1 = 155
        if _p1 == 155:
            _r32 = range(1, NP1 + 1)
            for J in _r32:
                F_[oF+J*s1F+1] = YPOLE
            else: J = _r32.start + len(_r32)*_r32.step
            _p1 = 157
        if _p1 == 157:
            if NBDCND != 0:
                W_[oW+1] = float(IWSTOR)
                return
            _r33 = range(MSTART, MSTOP + 1)
            for I in _r33:
                F_[oF+I+NP1*s1F] = F_[oF+I+s1F]
            else: I = _r33.start + len(_r33)*_r33.step
            W_[oW+1] = float(IWSTOR)
            return
        break
