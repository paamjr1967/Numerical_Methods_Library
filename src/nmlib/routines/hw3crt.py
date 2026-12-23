from .._rt import _idiv
from .pois3d import pois3d

def hw3crt(_XS, _XF, _L, _LBDCND, _BDXS, _BDXF, _YS, _YF, _M, _MBDCND, _BDYS, _BDYF, _ZS, _ZF, _N, _NBDCND, _BDZS, _BDZF, _ELMBDA, _LDIMF, _MDIMF, _F, _PERTRB, _IERROR, _W):
    """Solve the standard seven-point finite difference approximation to the Helmholtz equation in Cartesian coordinates."""
    XS = _XS[0][_XS[1]]
    XF = _XF[0][_XF[1]]
    L = _L[0][_L[1]]
    LBDCND = _LBDCND[0][_LBDCND[1]]
    YS = _YS[0][_YS[1]]
    YF = _YF[0][_YF[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    ZS = _ZS[0][_ZS[1]]
    ZF = _ZF[0][_ZF[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    LDIMF = _LDIMF[0][_LDIMF[1]]
    MDIMF = _MDIMF[0][_MDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_, oIERROR = _IERROR
    IR_ = [0]
    DY = TWBYDY = C2 = DZ = TWBYDZ = C3 = DX = C1 = TWBYDX = XLP = YLP = ZLP = 0.0
    S1 = S2 = S = 0.0
    MSTART = MSTOP = MP1 = MP = MUNK = NP = NP1 = NSTART = NSTOP = NUNK = LP1 = LP = 0
    LSTART = LSTOP = J = K = LUNK = I = IWB = IWC = IWW = MSTPM1 = LSTPM1 = NSTPM1 = 0
    NPEROD = 0
    BDXS_, oBDXS_ = _BDXS
    s1BDXS = MDIMF
    oBDXS = oBDXS_ - s1BDXS - 1
    BDXF_, oBDXF_ = _BDXF
    s1BDXF = MDIMF
    oBDXF = oBDXF_ - s1BDXF - 1
    BDYS_, oBDYS_ = _BDYS
    s1BDYS = LDIMF
    oBDYS = oBDYS_ - s1BDYS - 1
    BDYF_, oBDYF_ = _BDYF
    s1BDYF = LDIMF
    oBDYF = oBDYF_ - s1BDYF - 1
    BDZS_, oBDZS_ = _BDZS
    s1BDZS = LDIMF
    oBDZS = oBDZS_ - s1BDZS - 1
    BDZF_, oBDZF_ = _BDZF
    s1BDZF = LDIMF
    oBDZF = oBDZF_ - s1BDZF - 1
    F_, oF_ = _F
    s1F = LDIMF
    s2F = s1F*MDIMF
    oF = oF_ - s1F - s2F - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if XF <= XS:
                IERROR_[oIERROR] = 1
            if L < 5:
                IERROR_[oIERROR] = 2
            if LBDCND < 0 or LBDCND > 4:
                IERROR_[oIERROR] = 3
            if YF <= YS:
                IERROR_[oIERROR] = 4
            if M < 5:
                IERROR_[oIERROR] = 5
            if MBDCND < 0 or MBDCND > 4:
                IERROR_[oIERROR] = 6
            if ZF <= ZS:
                IERROR_[oIERROR] = 7
            if N < 5:
                IERROR_[oIERROR] = 8
            if NBDCND < 0 or NBDCND > 4:
                IERROR_[oIERROR] = 9
            if LDIMF < L + 1:
                IERROR_[oIERROR] = 10
            if MDIMF < M + 1:
                IERROR_[oIERROR] = 11
            if IERROR_[oIERROR] != 0:
                return
            DY = (YF - YS)/M
            TWBYDY = 2.0/DY
            C2 = 1.0/(DY*DY)
            MSTART = 1
            MSTOP = M
            MP1 = M + 1
            MP = MBDCND + 1
            _t2 = MP
            if _t2 == 1:
                _p1 = 104
                continue
            if _t2 == 2:
                _p1 = 101
                continue
            if _t2 == 3:
                _p1 = 101
                continue
            if _t2 == 4:
                _p1 = 102
                continue
            if _t2 == 5:
                _p1 = 102
                continue
            _p1 = 101
        if _p1 == 101:
            MSTART = 2
            _p1 = 102
        if _p1 == 102:
            _t3 = MP
            if _t3 == 1:
                _p1 = 104
                continue
            if _t3 == 2:
                _p1 = 104
                continue
            if _t3 == 3:
                _p1 = 103
                continue
            if _t3 == 4:
                _p1 = 103
                continue
            if _t3 == 5:
                _p1 = 104
                continue
            _p1 = 103
        if _p1 == 103:
            MSTOP = MP1
            _p1 = 104
        if _p1 == 104:
            MUNK = MSTOP - MSTART + 1
            DZ = (ZF - ZS)/N
            TWBYDZ = 2.0/DZ
            NP = NBDCND + 1
            C3 = 1.0/(DZ*DZ)
            NP1 = N + 1
            NSTART = 1
            NSTOP = N
            _t4 = NP
            if _t4 == 1:
                _p1 = 108
                continue
            if _t4 == 2:
                _p1 = 105
                continue
            if _t4 == 3:
                _p1 = 105
                continue
            if _t4 == 4:
                _p1 = 106
                continue
            if _t4 == 5:
                _p1 = 106
                continue
            _p1 = 105
        if _p1 == 105:
            NSTART = 2
            _p1 = 106
        if _p1 == 106:
            _t5 = NP
            if _t5 == 1:
                _p1 = 108
                continue
            if _t5 == 2:
                _p1 = 108
                continue
            if _t5 == 3:
                _p1 = 107
                continue
            if _t5 == 4:
                _p1 = 107
                continue
            if _t5 == 5:
                _p1 = 108
                continue
            _p1 = 107
        if _p1 == 107:
            NSTOP = NP1
            _p1 = 108
        if _p1 == 108:
            NUNK = NSTOP - NSTART + 1
            LP1 = L + 1
            DX = (XF - XS)/L
            C1 = 1.0/(DX*DX)
            TWBYDX = 2.0/DX
            LP = LBDCND + 1
            LSTART = 1
            LSTOP = L
            _t6 = LP
            if _t6 == 1:
                _p1 = 122
                continue
            if _t6 == 2:
                _p1 = 109
                continue
            if _t6 == 3:
                _p1 = 109
                continue
            if _t6 == 4:
                _p1 = 112
                continue
            if _t6 == 5:
                _p1 = 112
                continue
            _p1 = 109
        if _p1 == 109:
            LSTART = 2
            for J in range(MSTART, MSTOP + 1):
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+J*s1F+K*s2F+2] = F_[oF+J*s1F+K*s2F+2] - C1*F_[oF+J*s1F+K*s2F+1]
            _p1 = 115
            continue
        if _p1 == 112:
            for J in range(MSTART, MSTOP + 1):
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+J*s1F+K*s2F+1] = F_[oF+J*s1F+K*s2F+1] + TWBYDX*BDXS_[oBDXS+J+K*s1BDXS]
            _p1 = 115
        if _p1 == 115:
            _t7 = LP
            if _t7 == 1:
                _p1 = 122
                continue
            if _t7 == 2:
                _p1 = 116
                continue
            if _t7 == 3:
                _p1 = 119
                continue
            if _t7 == 4:
                _p1 = 119
                continue
            if _t7 == 5:
                _p1 = 116
                continue
            _p1 = 116
        if _p1 == 116:
            for J in range(MSTART, MSTOP + 1):
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+L+J*s1F+K*s2F] = F_[oF+L+J*s1F+K*s2F] - C1*F_[oF+LP1+J*s1F+K*s2F]
            _p1 = 122
            continue
        if _p1 == 119:
            LSTOP = LP1
            for J in range(MSTART, MSTOP + 1):
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+LP1+J*s1F+K*s2F] = F_[oF+LP1+J*s1F+K*s2F] - TWBYDX*BDXF_[oBDXF+J+K*s1BDXF]
            _p1 = 122
        if _p1 == 122:
            LUNK = LSTOP - LSTART + 1
            _t8 = MP
            if _t8 == 1:
                _p1 = 136
                continue
            if _t8 == 2:
                _p1 = 123
                continue
            if _t8 == 3:
                _p1 = 123
                continue
            if _t8 == 4:
                _p1 = 126
                continue
            if _t8 == 5:
                _p1 = 126
                continue
            _p1 = 123
        if _p1 == 123:
            _r9 = range(LSTART, LSTOP + 1)
            for I in _r9:
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+I+2*s1F+K*s2F] = F_[oF+I+2*s1F+K*s2F] - C2*F_[oF+I+s1F+K*s2F]
            else: I = _r9.start + len(_r9)*_r9.step
            _p1 = 129
            continue
        if _p1 == 126:
            _r10 = range(LSTART, LSTOP + 1)
            for I in _r10:
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+I+s1F+K*s2F] = F_[oF+I+s1F+K*s2F] + TWBYDY*BDYS_[oBDYS+I+K*s1BDYS]
            else: I = _r10.start + len(_r10)*_r10.step
            _p1 = 129
        if _p1 == 129:
            _t11 = MP
            if _t11 == 1:
                _p1 = 136
                continue
            if _t11 == 2:
                _p1 = 130
                continue
            if _t11 == 3:
                _p1 = 133
                continue
            if _t11 == 4:
                _p1 = 133
                continue
            if _t11 == 5:
                _p1 = 130
                continue
            _p1 = 130
        if _p1 == 130:
            _r12 = range(LSTART, LSTOP + 1)
            for I in _r12:
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+I+M*s1F+K*s2F] = F_[oF+I+M*s1F+K*s2F] - C2*F_[oF+I+MP1*s1F+K*s2F]
            else: I = _r12.start + len(_r12)*_r12.step
            _p1 = 136
            continue
        if _p1 == 133:
            _r13 = range(LSTART, LSTOP + 1)
            for I in _r13:
                for K in range(NSTART, NSTOP + 1):
                    F_[oF+I+MP1*s1F+K*s2F] = F_[oF+I+MP1*s1F+K*s2F] - TWBYDY*BDYF_[oBDYF+I+K*s1BDYF]
            else: I = _r13.start + len(_r13)*_r13.step
            _p1 = 136
        if _p1 == 136:
            _t14 = NP
            if _t14 == 1:
                _p1 = 150
                continue
            if _t14 == 2:
                _p1 = 137
                continue
            if _t14 == 3:
                _p1 = 137
                continue
            if _t14 == 4:
                _p1 = 140
                continue
            if _t14 == 5:
                _p1 = 140
                continue
            _p1 = 137
        if _p1 == 137:
            _r15 = range(LSTART, LSTOP + 1)
            for I in _r15:
                for J in range(MSTART, MSTOP + 1):
                    F_[oF+I+J*s1F+2*s2F] = F_[oF+I+J*s1F+2*s2F] - C3*F_[oF+I+J*s1F+s2F]
            else: I = _r15.start + len(_r15)*_r15.step
            _p1 = 143
            continue
        if _p1 == 140:
            _r16 = range(LSTART, LSTOP + 1)
            for I in _r16:
                for J in range(MSTART, MSTOP + 1):
                    F_[oF+I+J*s1F+s2F] = F_[oF+I+J*s1F+s2F] + TWBYDZ*BDZS_[oBDZS+I+J*s1BDZS]
            else: I = _r16.start + len(_r16)*_r16.step
            _p1 = 143
        if _p1 == 143:
            _t17 = NP
            if _t17 == 1:
                _p1 = 150
                continue
            if _t17 == 2:
                _p1 = 144
                continue
            if _t17 == 3:
                _p1 = 147
                continue
            if _t17 == 4:
                _p1 = 147
                continue
            if _t17 == 5:
                _p1 = 144
                continue
            _p1 = 144
        if _p1 == 144:
            _r18 = range(LSTART, LSTOP + 1)
            for I in _r18:
                for J in range(MSTART, MSTOP + 1):
                    F_[oF+I+J*s1F+N*s2F] = F_[oF+I+J*s1F+N*s2F] - C3*F_[oF+I+J*s1F+NP1*s2F]
            else: I = _r18.start + len(_r18)*_r18.step
            _p1 = 150
            continue
        if _p1 == 147:
            _r19 = range(LSTART, LSTOP + 1)
            for I in _r19:
                for J in range(MSTART, MSTOP + 1):
                    F_[oF+I+J*s1F+NP1*s2F] = F_[oF+I+J*s1F+NP1*s2F] - TWBYDZ*BDZF_[oBDZF+I+J*s1BDZF]
            else: I = _r19.start + len(_r19)*_r19.step
            _p1 = 150
        if _p1 == 150:
            IWB = NUNK + 1
            IWC = IWB + NUNK
            IWW = IWC + NUNK
            for K in range(1, NUNK + 1):
                I = IWC + K - 1
                W_[oW+K] = C3
                W_[oW+I] = C3
                I = IWB + K - 1
                W_[oW+I] = -(2.0*C3) + ELMBDA
            _t20 = NP
            if _t20 == 1:
                _p1 = 155
                continue
            if _t20 == 2:
                _p1 = 155
                continue
            if _t20 == 3:
                _p1 = 153
                continue
            if _t20 == 4:
                _p1 = 152
                continue
            if _t20 == 5:
                _p1 = 152
                continue
            _p1 = 152
        if _p1 == 152:
            W_[oW+IWC] = 2.0*C3
            _p1 = 153
        if _p1 == 153:
            _t21 = NP
            if _t21 == 1:
                _p1 = 155
                continue
            if _t21 == 2:
                _p1 = 155
                continue
            if _t21 == 3:
                _p1 = 154
                continue
            if _t21 == 4:
                _p1 = 154
                continue
            if _t21 == 5:
                _p1 = 155
                continue
            _p1 = 154
        if _p1 == 154:
            W_[oW+IWB-1] = 2.0*C3
            _p1 = 155
        if _p1 == 155:
            PERTRB_[oPERTRB] = 0.0
            _t22 = LP
            if _t22 == 1:
                _p1 = 156
                continue
            if _t22 == 2:
                _p1 = 172
                continue
            if _t22 == 3:
                _p1 = 172
                continue
            if _t22 == 4:
                _p1 = 156
                continue
            if _t22 == 5:
                _p1 = 172
                continue
            _p1 = 156
        if _p1 == 156:
            _t23 = MP
            if _t23 == 1:
                _p1 = 157
                continue
            if _t23 == 2:
                _p1 = 172
                continue
            if _t23 == 3:
                _p1 = 172
                continue
            if _t23 == 4:
                _p1 = 157
                continue
            if _t23 == 5:
                _p1 = 172
                continue
            _p1 = 157
        if _p1 == 157:
            _t24 = NP
            if _t24 == 1:
                _p1 = 158
                continue
            if _t24 == 2:
                _p1 = 172
                continue
            if _t24 == 3:
                _p1 = 172
                continue
            if _t24 == 4:
                _p1 = 158
                continue
            if _t24 == 5:
                _p1 = 172
                continue
            _p1 = 158
        if _p1 == 158:
            _t25 = ELMBDA
            if _t25 < 0:
                _p1 = 172
                continue
            if _t25 == 0:
                _p1 = 160
                continue
            _p1 = 159
            continue
        if _p1 == 159:
            IERROR_[oIERROR] = 12
            _p1 = 172
            continue
        if _p1 == 160:
            MSTPM1 = MSTOP - 1
            LSTPM1 = LSTOP - 1
            NSTPM1 = NSTOP - 1
            XLP = float(_idiv(2 + LP, 3))
            YLP = float(_idiv(2 + MP, 3))
            ZLP = float(_idiv(2 + NP, 3))
            S1 = 0.0
            for K in range(2, NSTPM1 + 1):
                for J in range(2, MSTPM1 + 1):
                    _r26 = range(2, LSTPM1 + 1)
                    for I in _r26:
                        S1 = S1 + F_[oF+I+J*s1F+K*s2F]
                    else: I = _r26.start + len(_r26)*_r26.step
                    S1 = S1 + (F_[oF+J*s1F+K*s2F+1] + F_[oF+LSTOP+J*s1F+K*s2F])/XLP
                S2 = 0.0
                _r27 = range(2, LSTPM1 + 1)
                for I in _r27:
                    S2 = S2 + F_[oF+I+s1F+K*s2F] + F_[oF+I+MSTOP*s1F+K*s2F]
                else: I = _r27.start + len(_r27)*_r27.step
                S2 = (S2 + (F_[oF+s1F+K*s2F+1] + F_[oF+MSTOP*s1F+K*s2F+1] + F_[oF+LSTOP+s1F+K*s2F] + F_[oF+LSTOP+MSTOP*s1F+K*s2F])/XLP)/YLP
                S1 = S1 + S2
            S = (F_[oF+s1F+s2F+1] + F_[oF+LSTOP+s1F+s2F] + F_[oF+s1F+NSTOP*s2F+1] + F_[oF+LSTOP+s1F+NSTOP*s2F] + F_[oF+MSTOP*s1F+s2F+1] + F_[oF+LSTOP+MSTOP*s1F+s2F] + F_[oF+MSTOP*s1F+NSTOP*s2F+1] + F_[oF+LSTOP+MSTOP*s1F+NSTOP*s2F])/(XLP*YLP)
            for J in range(2, MSTPM1 + 1):
                _r28 = range(2, LSTPM1 + 1)
                for I in _r28:
                    S = S + F_[oF+I+J*s1F+s2F] + F_[oF+I+J*s1F+NSTOP*s2F]
                else: I = _r28.start + len(_r28)*_r28.step
            S2 = 0.0
            _r29 = range(2, LSTPM1 + 1)
            for I in _r29:
                S2 = S2 + F_[oF+I+s1F+s2F] + F_[oF+I+s1F+NSTOP*s2F] + F_[oF+I+MSTOP*s1F+s2F] + F_[oF+I+MSTOP*s1F+NSTOP*s2F]
            else: I = _r29.start + len(_r29)*_r29.step
            S = S2/YLP + S
            S2 = 0.0
            for J in range(2, MSTPM1 + 1):
                S2 = S2 + F_[oF+J*s1F+s2F+1] + F_[oF+J*s1F+NSTOP*s2F+1] + F_[oF+LSTOP+J*s1F+s2F] + F_[oF+LSTOP+J*s1F+NSTOP*s2F]
            S = S2/XLP + S
            PERTRB_[oPERTRB] = (S/ZLP + S1)/((LUNK + 1.0 - XLP)*(MUNK + 1.0 - YLP)*(NUNK + 1.0 - ZLP))
            _r30 = range(1, LUNK + 1)
            for I in _r30:
                for J in range(1, MUNK + 1):
                    for K in range(1, NUNK + 1):
                        F_[oF+I+J*s1F+K*s2F] = F_[oF+I+J*s1F+K*s2F] - PERTRB_[oPERTRB]
            else: I = _r30.start + len(_r30)*_r30.step
            _p1 = 172
        if _p1 == 172:
            NPEROD = 0
            if NBDCND != 0:
                NPEROD = 1
                W_[oW+1] = 0.0
                W_[oW+IWW-1] = 0.0
            pois3d(_LBDCND, ([LUNK], 0), ([C1], 0), _MBDCND, ([MUNK], 0), ([C2], 0), ([NPEROD], 0), ([NUNK], 0), _W, (W_, oW+IWB), (W_, oW+IWC), _LDIMF, _MDIMF, (F_, oF+LSTART+MSTART*s1F+NSTART*s2F), (IR_, 0), (W_, oW+IWW))
            if LP == 1:
                if MP == 1:
                    for K in range(NSTART, NSTOP + 1):
                        F_[oF+MP1*s1F+K*s2F+1] = F_[oF+s1F+K*s2F+1]
                    MSTOP = MP1
                if NP == 1:
                    for J in range(MSTART, MSTOP + 1):
                        F_[oF+J*s1F+NP1*s2F+1] = F_[oF+J*s1F+s2F+1]
                    NSTOP = NP1
                for J in range(MSTART, MSTOP + 1):
                    for K in range(NSTART, NSTOP + 1):
                        F_[oF+LP1+J*s1F+K*s2F] = F_[oF+J*s1F+K*s2F+1]
            if MP == 1:
                if NP == 1:
                    _r31 = range(LSTART, LSTOP + 1)
                    for I in _r31:
                        F_[oF+I+s1F+NP1*s2F] = F_[oF+I+s1F+s2F]
                    else: I = _r31.start + len(_r31)*_r31.step
                    NSTOP = NP1
                _r32 = range(LSTART, LSTOP + 1)
                for I in _r32:
                    for K in range(NSTART, NSTOP + 1):
                        F_[oF+I+MP1*s1F+K*s2F] = F_[oF+I+s1F+K*s2F]
                else: I = _r32.start + len(_r32)*_r32.step
            if NP != 1:
                return
            _r33 = range(LSTART, LSTOP + 1)
            for I in _r33:
                for J in range(MSTART, MSTOP + 1):
                    F_[oF+I+J*s1F+NP1*s2F] = F_[oF+I+J*s1F+s2F]
            else: I = _r33.start + len(_r33)*_r33.step
            return
        break
