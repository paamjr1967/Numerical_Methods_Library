from .genbun import genbun

def hwscrt(_A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solves the standard five-point finite difference approximation to the Helmholtz equation in Cartesian coordinates."""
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
    NPEROD = MPEROD = NP = NP1 = MP = MP1 = NSTART = NSTOP = NSKIP = NUNK = MSTART = MSTOP = 0
    MSKIP = J = MUNK = I = ID2 = ID3 = ID4 = MSP1 = MSTM1 = NSP1 = NSTM1 = 0
    DELTAX = TWDELX = DELXSQ = DELTAY = TWDELY = DELYSQ = S = ST2 = A1 = A2 = S1 = 0.0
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
            if A >= B:
                IERROR_[oIERROR] = 1
            if MBDCND < 0 or MBDCND > 4:
                IERROR_[oIERROR] = 2
            if C >= D:
                IERROR_[oIERROR] = 3
            if N <= 3:
                IERROR_[oIERROR] = 4
            if NBDCND < 0 or NBDCND > 4:
                IERROR_[oIERROR] = 5
            if IDIMF < M + 1:
                IERROR_[oIERROR] = 7
            if M <= 3:
                IERROR_[oIERROR] = 8
            if IERROR_[oIERROR] != 0:
                return
            NPEROD = NBDCND
            MPEROD = 0
            if MBDCND > 0:
                MPEROD = 1
            DELTAX = (B - A)/M
            TWDELX = 2.0/DELTAX
            DELXSQ = 1.0/(DELTAX*DELTAX)
            DELTAY = (D - C)/N
            TWDELY = 2.0/DELTAY
            DELYSQ = 1.0/(DELTAY*DELTAY)
            NP = NBDCND + 1
            NP1 = N + 1
            MP = MBDCND + 1
            MP1 = M + 1
            NSTART = 1
            NSTOP = N
            NSKIP = 1
            _t2 = NP
            if _t2 == 1:
                _p1 = 104
                continue
            if _t2 == 2:
                _p1 = 101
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
            _p1 = 101
        if _p1 == 101:
            NSTART = 2
            _p1 = 104
            continue
        if _p1 == 102:
            NSTART = 2
            _p1 = 103
        if _p1 == 103:
            NSTOP = NP1
            NSKIP = 2
            _p1 = 104
        if _p1 == 104:
            NUNK = NSTOP - NSTART + 1
            MSTART = 1
            MSTOP = M
            MSKIP = 1
            _t3 = MP
            if _t3 == 1:
                _p1 = 117
                continue
            if _t3 == 2:
                _p1 = 105
                continue
            if _t3 == 3:
                _p1 = 106
                continue
            if _t3 == 4:
                _p1 = 109
                continue
            if _t3 == 5:
                _p1 = 110
                continue
            _p1 = 105
        if _p1 == 105:
            MSTART = 2
            _p1 = 107
            continue
        if _p1 == 106:
            MSTART = 2
            MSTOP = MP1
            MSKIP = 2
            _p1 = 107
        if _p1 == 107:
            _r4 = range(NSTART, NSTOP + 1)
            for J in _r4:
                F_[oF+J*s1F+2] = F_[oF+J*s1F+2] - F_[oF+J*s1F+1]*DELXSQ
            else: J = _r4.start + len(_r4)*_r4.step
            _p1 = 112
            continue
        if _p1 == 109:
            MSTOP = MP1
            MSKIP = 2
            _p1 = 110
        if _p1 == 110:
            _r5 = range(NSTART, NSTOP + 1)
            for J in _r5:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + BDA_[oBDA+J]*TWDELX
            else: J = _r5.start + len(_r5)*_r5.step
            _p1 = 112
        if _p1 == 112:
            _t6 = MSKIP
            if _t6 == 1:
                _p1 = 113
                continue
            if _t6 == 2:
                _p1 = 115
                continue
            _p1 = 113
        if _p1 == 113:
            _r7 = range(NSTART, NSTOP + 1)
            for J in _r7:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - F_[oF+MP1+J*s1F]*DELXSQ
            else: J = _r7.start + len(_r7)*_r7.step
            _p1 = 117
            continue
        if _p1 == 115:
            _r8 = range(NSTART, NSTOP + 1)
            for J in _r8:
                F_[oF+MP1+J*s1F] = F_[oF+MP1+J*s1F] - BDB_[oBDB+J]*TWDELX
            else: J = _r8.start + len(_r8)*_r8.step
            _p1 = 117
        if _p1 == 117:
            MUNK = MSTOP - MSTART + 1
            _t9 = NP
            if _t9 == 1:
                _p1 = 127
                continue
            if _t9 == 2:
                _p1 = 118
                continue
            if _t9 == 3:
                _p1 = 118
                continue
            if _t9 == 4:
                _p1 = 120
                continue
            if _t9 == 5:
                _p1 = 120
                continue
            _p1 = 118
        if _p1 == 118:
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+2*s1F] = F_[oF+I+2*s1F] - F_[oF+I+s1F]*DELYSQ
            _p1 = 122
            continue
        if _p1 == 120:
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] + BDC_[oBDC+I]*TWDELY
            _p1 = 122
        if _p1 == 122:
            _t10 = NSKIP
            if _t10 == 1:
                _p1 = 123
                continue
            if _t10 == 2:
                _p1 = 125
                continue
            _p1 = 123
        if _p1 == 123:
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - F_[oF+I+NP1*s1F]*DELYSQ
            _p1 = 127
            continue
        if _p1 == 125:
            for I in range(MSTART, MSTOP + 1):
                F_[oF+I+NP1*s1F] = F_[oF+I+NP1*s1F] - BDD_[oBDD+I]*TWDELY
            _p1 = 127
        if _p1 == 127:
            DELYSQ = DELTAY*DELTAY
            for I in range(MSTART, MSTOP + 1):
                _r11 = range(NSTART, NSTOP + 1)
                for J in _r11:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F]*DELYSQ
                else: J = _r11.start + len(_r11)*_r11.step
            ID2 = MUNK
            ID3 = ID2 + MUNK
            ID4 = ID3 + MUNK
            S = DELYSQ*DELXSQ
            ST2 = 2.0*S
            for I in range(1, MUNK + 1):
                W_[oW+I] = S
                J = ID2 + I
                W_[oW+J] = -ST2 + ELMBDA*DELYSQ
                J = ID3 + I
                W_[oW+J] = S
            if MP != 1:
                W_[oW+1] = 0.0
                W_[oW+ID4] = 0.0
            _t12 = MP
            if _t12 == 1:
                _p1 = 135
                continue
            if _t12 == 2:
                _p1 = 135
                continue
            if _t12 == 3:
                _p1 = 132
                continue
            if _t12 == 4:
                _p1 = 133
                continue
            if _t12 == 5:
                _p1 = 134
                continue
            _p1 = 132
        if _p1 == 132:
            W_[oW+ID2] = ST2
            _p1 = 135
            continue
        if _p1 == 133:
            W_[oW+ID2] = ST2
            _p1 = 134
        if _p1 == 134:
            W_[oW+ID3+1] = ST2
            _p1 = 135
        if _p1 == 135:
            PERTRB_[oPERTRB] = 0.0
            _t13 = ELMBDA
            if _t13 < 0:
                _p1 = 144
                continue
            if _t13 == 0:
                _p1 = 137
                continue
            _p1 = 136
            continue
        if _p1 == 136:
            IERROR_[oIERROR] = 6
            _p1 = 144
            continue
        if _p1 == 137:
            if (NBDCND == 0 or NBDCND == 3) and (MBDCND == 0 or MBDCND == 3):
                A1 = 1.0
                A2 = 1.0
                if NBDCND == 3:
                    A2 = 2.0
                if MBDCND == 3:
                    A1 = 2.0
                S1 = 0.0
                MSP1 = MSTART + 1
                MSTM1 = MSTOP - 1
                NSP1 = NSTART + 1
                NSTM1 = NSTOP - 1
                _r14 = range(NSP1, NSTM1 + 1)
                for J in _r14:
                    S = 0.0
                    for I in range(MSP1, MSTM1 + 1):
                        S = S + F_[oF+I+J*s1F]
                    S1 = S1 + S*A1 + F_[oF+MSTART+J*s1F] + F_[oF+MSTOP+J*s1F]
                else: J = _r14.start + len(_r14)*_r14.step
                S1 = A2*S1
                S = 0.0
                for I in range(MSP1, MSTM1 + 1):
                    S = S + F_[oF+I+NSTART*s1F] + F_[oF+I+NSTOP*s1F]
                S1 = S1 + S*A1 + F_[oF+MSTART+NSTART*s1F] + F_[oF+MSTART+NSTOP*s1F] + F_[oF+MSTOP+NSTART*s1F] + F_[oF+MSTOP+NSTOP*s1F]
                S = (2.0 + (NUNK - 2)*A2)*(2.0 + (MUNK - 2)*A1)
                PERTRB_[oPERTRB] = S1/S
                _r15 = range(NSTART, NSTOP + 1)
                for J in _r15:
                    for I in range(MSTART, MSTOP + 1):
                        F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - PERTRB_[oPERTRB]
                else: J = _r15.start + len(_r15)*_r15.step
                PERTRB_[oPERTRB] = PERTRB_[oPERTRB]/DELYSQ
            _p1 = 144
        if _p1 == 144:
            genbun(([NPEROD], 0), ([NUNK], 0), ([MPEROD], 0), ([MUNK], 0), (W_, oW+1), (W_, oW+ID2+1), (W_, oW+ID3+1), _IDIMF, (F_, oF+MSTART+NSTART*s1F), (IERR1_, 0), (W_, oW+ID4+1))
            W_[oW+1] = W_[oW+ID4+1] + 3*MUNK
            if NBDCND == 0:
                for I in range(MSTART, MSTOP + 1):
                    F_[oF+I+NP1*s1F] = F_[oF+I+s1F]
            if MBDCND != 0:
                return
            _r16 = range(NSTART, NSTOP + 1)
            for J in _r16:
                F_[oF+MP1+J*s1F] = F_[oF+J*s1F+1]
            else: J = _r16.start + len(_r16)*_r16.step
            if NBDCND == 0:
                F_[oF+MP1+NP1*s1F] = F_[oF+NP1*s1F+1]
            return
        break
