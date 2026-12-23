from .._rt import sin
from .genbun import genbun

def hwsss1(_TS, _TF, _M, _MBDCND, _BDTS, _BDTF, _PS, _PF, _N, _NBDCND, _BDPS, _BDPF, _ELMBDA, _F, _IDIMF, _PERTRB, _AM, _BM, _CM, _SN, _SS, _SINT, _D):
    """Subsidiary to HWSSSP"""
    TS = _TS[0][_TS[1]]
    TF = _TF[0][_TF[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    PS = _PS[0][_PS[1]]
    PF = _PF[0][_PF[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    IDIMF = _IDIMF[0][_IDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_ = [0]
    MP1 = NP1 = I = INP = ISP = MBR = ITS = ITF = ITSP = ITFM = MUNK = IID = 0
    II = NBR = JPS = JPF = JPSP = JPFM = NUNK = ISING = J = 0
    FN = FM = DTH = HDTH = TDT = DPHI = TDP = DPHI2 = DTH2 = CP = WP = FIM1 = 0.0
    THETA = T1 = AT = CT = WTS = WTF = WPS = WPF = FJJ = CF = SUM = SUM1 = 0.0
    HNE = YHLD = SUM2 = DFN = DNN = DSN = CNP = HLD = DFS = DSS = DNS = CSP = 0.0
    RTN = RTS = DEN = 0.0
    BDTS_, oBDTS_ = _BDTS
    oBDTS = oBDTS_ - 1
    BDTF_, oBDTF_ = _BDTF
    oBDTF = oBDTF_ - 1
    BDPS_, oBDPS_ = _BDPS
    oBDPS = oBDPS_ - 1
    BDPF_, oBDPF_ = _BDPF
    oBDPF = oBDPF_ - 1
    F_, oF_ = _F
    s1F = IDIMF
    oF = oF_ - s1F - 1
    AM_, oAM_ = _AM
    oAM = oAM_ - 1
    BM_, oBM_ = _BM
    oBM = oBM_ - 1
    CM_, oCM_ = _CM
    oCM = oCM_ - 1
    SN_, oSN_ = _SN
    oSN = oSN_ - 1
    SS_, oSS_ = _SS
    oSS = oSS_ - 1
    SINT_, oSINT_ = _SINT
    oSINT = oSINT_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            MP1 = M + 1
            NP1 = N + 1
            FN = float(N)
            FM = float(M)
            DTH = (TF - TS)/FM
            HDTH = DTH/2.0
            TDT = DTH + DTH
            DPHI = (PF - PS)/FN
            TDP = DPHI + DPHI
            DPHI2 = DPHI*DPHI
            DTH2 = DTH*DTH
            CP = 4.0/(FN*DTH2)
            WP = FN*sin(HDTH)/4.0
            _r2 = range(1, MP1 + 1)
            for I in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        FIM1 = float(I - 1)
                        THETA = FIM1*DTH + TS
                        SINT_[oSINT+I] = sin(THETA)
                        _t4 = SINT_[oSINT+I]
                        if _t4 < 0:
                            _p3 = 101
                            continue
                        if _t4 == 0:
                            _j = 102
                            break
                        _p3 = 101
                        continue
                    if _p3 == 101:
                        T1 = 1.0/(DTH2*SINT_[oSINT+I])
                        AM_[oAM+I] = T1*sin(THETA - HDTH)
                        CM_[oCM+I] = T1*sin(THETA + HDTH)
                        BM_[oBM+I] = -AM_[oAM+I] - CM_[oCM+I] + ELMBDA
                    break
                if _j:
                    _j = 0; continue
            else: I = _r2.start + len(_r2)*_r2.step
            INP = 0
            ISP = 0
            MBR = MBDCND + 1
            _t5 = MBR
            if _t5 == 1:
                _p1 = 103
                continue
            if _t5 == 2:
                _p1 = 104
                continue
            if _t5 == 3:
                _p1 = 104
                continue
            if _t5 == 4:
                _p1 = 105
                continue
            if _t5 == 5:
                _p1 = 105
                continue
            if _t5 == 6:
                _p1 = 106
                continue
            if _t5 == 7:
                _p1 = 106
                continue
            if _t5 == 8:
                _p1 = 104
                continue
            if _t5 == 9:
                _p1 = 105
                continue
            if _t5 == 10:
                _p1 = 106
                continue
            _p1 = 103
        if _p1 == 103:
            ITS = 1
            _p1 = 107
            continue
        if _p1 == 104:
            AT = AM_[oAM+2]
            ITS = 2
            _p1 = 107
            continue
        if _p1 == 105:
            AT = AM_[oAM+1]
            ITS = 1
            CM_[oCM+1] = AM_[oAM+1] + CM_[oCM+1]
            _p1 = 107
            continue
        if _p1 == 106:
            AT = AM_[oAM+2]
            INP = 1
            ITS = 2
            _p1 = 107
        if _p1 == 107:
            _t6 = MBR
            if _t6 == 1:
                _p1 = 108
                continue
            if _t6 == 2:
                _p1 = 109
                continue
            if _t6 == 3:
                _p1 = 110
                continue
            if _t6 == 4:
                _p1 = 110
                continue
            if _t6 == 5:
                _p1 = 109
                continue
            if _t6 == 6:
                _p1 = 109
                continue
            if _t6 == 7:
                _p1 = 110
                continue
            if _t6 == 8:
                _p1 = 111
                continue
            if _t6 == 9:
                _p1 = 111
                continue
            if _t6 == 10:
                _p1 = 111
                continue
            _p1 = 108
        if _p1 == 108:
            ITF = M
            _p1 = 112
            continue
        if _p1 == 109:
            CT = CM_[oCM+M]
            ITF = M
            _p1 = 112
            continue
        if _p1 == 110:
            CT = CM_[oCM+M+1]
            AM_[oAM+M+1] = AM_[oAM+M+1] + CM_[oCM+M+1]
            ITF = M + 1
            _p1 = 112
            continue
        if _p1 == 111:
            ITF = M
            ISP = 1
            CT = CM_[oCM+M]
            _p1 = 112
        if _p1 == 112:
            ITSP = ITS + 1
            ITFM = ITF - 1
            WTS = SINT_[oSINT+ITS+1]*AM_[oAM+ITS+1]/CM_[oCM+ITS]
            WTF = SINT_[oSINT+ITF-1]*CM_[oCM+ITF-1]/AM_[oAM+ITF]
            MUNK = ITF - ITS + 1
            _t7 = ISP
            if _t7 <= 0:
                _p1 = 116
                continue
            _p1 = 113
            continue
        if _p1 == 113:
            D_[oD+ITS] = CM_[oCM+ITS]/BM_[oBM+ITS]
            _r8 = range(ITSP, M + 1)
            for I in _r8:
                D_[oD+I] = CM_[oCM+I]/(BM_[oBM+I] - AM_[oAM+I]*D_[oD+I-1])
            else: I = _r8.start + len(_r8)*_r8.step
            SS_[oSS+M] = -D_[oD+M]
            IID = M - ITS
            for II in range(1, IID + 1):
                I = M - II
                SS_[oSS+I] = -(D_[oD+I]*SS_[oSS+I+1])
            SS_[oSS+M+1] = 1.0
            _p1 = 116
        if _p1 == 116:
            _t9 = INP
            if _t9 <= 0:
                _p1 = 120
                continue
            _p1 = 117
            continue
        if _p1 == 117:
            SN_[oSN+1] = 1.0
            D_[oD+ITF] = AM_[oAM+ITF]/BM_[oBM+ITF]
            IID = ITF - 2
            for II in range(1, IID + 1):
                I = ITF - II
                D_[oD+I] = AM_[oAM+I]/(BM_[oBM+I] - CM_[oCM+I]*D_[oD+I+1])
            SN_[oSN+2] = -D_[oD+2]
            _r10 = range(3, ITF + 1)
            for I in _r10:
                SN_[oSN+I] = -(D_[oD+I]*SN_[oSN+I-1])
            else: I = _r10.start + len(_r10)*_r10.step
            _p1 = 120
        if _p1 == 120:
            NBR = NBDCND + 1
            WPS = 1.0
            WPF = 1.0
            _t11 = NBR
            if _t11 == 1:
                _p1 = 121
                continue
            if _t11 == 2:
                _p1 = 122
                continue
            if _t11 == 3:
                _p1 = 122
                continue
            if _t11 == 4:
                _p1 = 123
                continue
            if _t11 == 5:
                _p1 = 123
                continue
            _p1 = 121
        if _p1 == 121:
            JPS = 1
            _p1 = 124
            continue
        if _p1 == 122:
            JPS = 2
            _p1 = 124
            continue
        if _p1 == 123:
            JPS = 1
            WPS = 0.5
            _p1 = 124
        if _p1 == 124:
            _t12 = NBR
            if _t12 == 1:
                _p1 = 125
                continue
            if _t12 == 2:
                _p1 = 126
                continue
            if _t12 == 3:
                _p1 = 127
                continue
            if _t12 == 4:
                _p1 = 127
                continue
            if _t12 == 5:
                _p1 = 126
                continue
            _p1 = 125
        if _p1 == 125:
            JPF = N
            _p1 = 128
            continue
        if _p1 == 126:
            JPF = N
            _p1 = 128
            continue
        if _p1 == 127:
            WPF = 0.5
            JPF = N + 1
            _p1 = 128
        if _p1 == 128:
            JPSP = JPS + 1
            JPFM = JPF - 1
            NUNK = JPF - JPS + 1
            FJJ = float(JPFM - JPSP + 1)
            _r13 = range(ITS, ITF + 1)
            for I in _r13:
                CF = DPHI2*SINT_[oSINT+I]*SINT_[oSINT+I]
                AM_[oAM+I] = CF*AM_[oAM+I]
                BM_[oBM+I] = CF*BM_[oBM+I]
                CM_[oCM+I] = CF*CM_[oCM+I]
            else: I = _r13.start + len(_r13)*_r13.step
            AM_[oAM+ITS] = 0.0
            CM_[oCM+ITF] = 0.0
            ISING = 0
            _t14 = MBR
            if _t14 == 1:
                _p1 = 130
                continue
            if _t14 == 2:
                _p1 = 138
                continue
            if _t14 == 3:
                _p1 = 138
                continue
            if _t14 == 4:
                _p1 = 130
                continue
            if _t14 == 5:
                _p1 = 138
                continue
            if _t14 == 6:
                _p1 = 138
                continue
            if _t14 == 7:
                _p1 = 130
                continue
            if _t14 == 8:
                _p1 = 138
                continue
            if _t14 == 9:
                _p1 = 130
                continue
            if _t14 == 10:
                _p1 = 130
                continue
            _p1 = 130
        if _p1 == 130:
            _t15 = NBR
            if _t15 == 1:
                _p1 = 131
                continue
            if _t15 == 2:
                _p1 = 138
                continue
            if _t15 == 3:
                _p1 = 138
                continue
            if _t15 == 4:
                _p1 = 131
                continue
            if _t15 == 5:
                _p1 = 138
                continue
            _p1 = 131
        if _p1 == 131:
            _t16 = ELMBDA
            if _t16 < 0:
                _p1 = 138
                continue
            _p1 = 132
            continue
        if _p1 == 132:
            ISING = 1
            SUM = WTS*WPS + WTS*WPF + WTF*WPS + WTF*WPF
            _t17 = INP
            if _t17 <= 0:
                _p1 = 134
                continue
            _p1 = 133
            continue
        if _p1 == 133:
            SUM = SUM + WP
            _p1 = 134
        if _p1 == 134:
            _t18 = ISP
            if _t18 <= 0:
                _p1 = 136
                continue
            _p1 = 135
            continue
        if _p1 == 135:
            SUM = SUM + WP
            _p1 = 136
        if _p1 == 136:
            SUM1 = 0.0
            _r19 = range(ITSP, ITFM + 1)
            for I in _r19:
                SUM1 = SUM1 + SINT_[oSINT+I]
            else: I = _r19.start + len(_r19)*_r19.step
            SUM = SUM + FJJ*(SUM1 + WTS + WTF)
            SUM = SUM + (WPS + WPF)*SUM1
            HNE = SUM
            _p1 = 138
        if _p1 == 138:
            _t20 = MBR
            if _t20 == 1:
                _p1 = 146
                continue
            if _t20 == 2:
                _p1 = 142
                continue
            if _t20 == 3:
                _p1 = 142
                continue
            if _t20 == 4:
                _p1 = 144
                continue
            if _t20 == 5:
                _p1 = 144
                continue
            if _t20 == 6:
                _p1 = 139
                continue
            if _t20 == 7:
                _p1 = 139
                continue
            if _t20 == 8:
                _p1 = 142
                continue
            if _t20 == 9:
                _p1 = 144
                continue
            if _t20 == 10:
                _p1 = 139
                continue
            _p1 = 139
        if _p1 == 139:
            _t21 = NBDCND - 3
            if _t21 < 0:
                _p1 = 146
                continue
            if _t21 == 0:
                _p1 = 140
                continue
            _p1 = 146
            continue
        if _p1 == 140:
            YHLD = F_[oF+JPS*s1F+1] - 4.0/(FN*DPHI*DTH2)*(BDPF_[oBDPF+2] - BDPS_[oBDPS+2])
            for J in range(1, NP1 + 1):
                F_[oF+J*s1F+1] = YHLD
            _p1 = 146
            continue
        if _p1 == 142:
            for J in range(JPS, JPF + 1):
                F_[oF+J*s1F+2] = F_[oF+J*s1F+2] - AT*F_[oF+J*s1F+1]
            _p1 = 146
            continue
        if _p1 == 144:
            for J in range(JPS, JPF + 1):
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + TDT*BDTS_[oBDTS+J]*AT
            _p1 = 146
        if _p1 == 146:
            _t22 = MBR
            if _t22 == 1:
                _p1 = 154
                continue
            if _t22 == 2:
                _p1 = 150
                continue
            if _t22 == 3:
                _p1 = 152
                continue
            if _t22 == 4:
                _p1 = 152
                continue
            if _t22 == 5:
                _p1 = 150
                continue
            if _t22 == 6:
                _p1 = 150
                continue
            if _t22 == 7:
                _p1 = 152
                continue
            if _t22 == 8:
                _p1 = 147
                continue
            if _t22 == 9:
                _p1 = 147
                continue
            if _t22 == 10:
                _p1 = 147
                continue
            _p1 = 147
        if _p1 == 147:
            _t23 = NBDCND - 3
            if _t23 < 0:
                _p1 = 154
                continue
            if _t23 == 0:
                _p1 = 148
                continue
            _p1 = 154
            continue
        if _p1 == 148:
            YHLD = F_[oF+M+JPS*s1F+1] - 4.0/(FN*DPHI*DTH2)*(BDPF_[oBDPF+M] - BDPS_[oBDPS+M])
            for J in range(1, NP1 + 1):
                F_[oF+M+J*s1F+1] = YHLD
            _p1 = 154
            continue
        if _p1 == 150:
            for J in range(JPS, JPF + 1):
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - CT*F_[oF+M+J*s1F+1]
            _p1 = 154
            continue
        if _p1 == 152:
            for J in range(JPS, JPF + 1):
                F_[oF+M+J*s1F+1] = F_[oF+M+J*s1F+1] - TDT*BDTF_[oBDTF+J]*CT
            _p1 = 154
        if _p1 == 154:
            _t24 = NBR
            if _t24 == 1:
                _p1 = 159
                continue
            if _t24 == 2:
                _p1 = 155
                continue
            if _t24 == 3:
                _p1 = 155
                continue
            if _t24 == 4:
                _p1 = 157
                continue
            if _t24 == 5:
                _p1 = 157
                continue
            _p1 = 155
        if _p1 == 155:
            _r25 = range(ITS, ITF + 1)
            for I in _r25:
                F_[oF+I+2*s1F] = F_[oF+I+2*s1F] - F_[oF+I+s1F]/(DPHI2*SINT_[oSINT+I]*SINT_[oSINT+I])
            else: I = _r25.start + len(_r25)*_r25.step
            _p1 = 159
            continue
        if _p1 == 157:
            _r26 = range(ITS, ITF + 1)
            for I in _r26:
                F_[oF+I+s1F] = F_[oF+I+s1F] + TDP*BDPS_[oBDPS+I]/(DPHI2*SINT_[oSINT+I]*SINT_[oSINT+I])
            else: I = _r26.start + len(_r26)*_r26.step
            _p1 = 159
        if _p1 == 159:
            _t27 = NBR
            if _t27 == 1:
                _p1 = 164
                continue
            if _t27 == 2:
                _p1 = 160
                continue
            if _t27 == 3:
                _p1 = 162
                continue
            if _t27 == 4:
                _p1 = 162
                continue
            if _t27 == 5:
                _p1 = 160
                continue
            _p1 = 160
        if _p1 == 160:
            _r28 = range(ITS, ITF + 1)
            for I in _r28:
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - F_[oF+I+(N + 1)*s1F]/(DPHI2*SINT_[oSINT+I]*SINT_[oSINT+I])
            else: I = _r28.start + len(_r28)*_r28.step
            _p1 = 164
            continue
        if _p1 == 162:
            _r29 = range(ITS, ITF + 1)
            for I in _r29:
                F_[oF+I+(N + 1)*s1F] = F_[oF+I+(N + 1)*s1F] - TDP*BDPF_[oBDPF+I]/(DPHI2*SINT_[oSINT+I]*SINT_[oSINT+I])
            else: I = _r29.start + len(_r29)*_r29.step
            _p1 = 164
        if _p1 == 164:
            PERTRB_[oPERTRB] = 0.0
            _t30 = ISING
            if _t30 < 0:
                _p1 = 165
                continue
            if _t30 == 0:
                _p1 = 176
                continue
            _p1 = 165
            continue
        if _p1 == 165:
            SUM = WTS*WPS*F_[oF+ITS+JPS*s1F] + WTS*WPF*F_[oF+ITS+JPF*s1F] + WTF*WPS*F_[oF+ITF+JPS*s1F] + WTF*WPF*F_[oF+ITF+JPF*s1F]
            _t31 = INP
            if _t31 <= 0:
                _p1 = 167
                continue
            _p1 = 166
            continue
        if _p1 == 166:
            SUM = SUM + WP*F_[oF+JPS*s1F+1]
            _p1 = 167
        if _p1 == 167:
            _t32 = ISP
            if _t32 <= 0:
                _p1 = 169
                continue
            _p1 = 168
            continue
        if _p1 == 168:
            SUM = SUM + WP*F_[oF+M+JPS*s1F+1]
            _p1 = 169
        if _p1 == 169:
            _r33 = range(ITSP, ITFM + 1)
            for I in _r33:
                SUM1 = 0.0
                for J in range(JPSP, JPFM + 1):
                    SUM1 = SUM1 + F_[oF+I+J*s1F]
                SUM = SUM + SINT_[oSINT+I]*SUM1
            else: I = _r33.start + len(_r33)*_r33.step
            SUM1 = 0.0
            SUM2 = 0.0
            for J in range(JPSP, JPFM + 1):
                SUM1 = SUM1 + F_[oF+ITS+J*s1F]
                SUM2 = SUM2 + F_[oF+ITF+J*s1F]
            SUM = SUM + WTS*SUM1 + WTF*SUM2
            SUM1 = 0.0
            SUM2 = 0.0
            _r34 = range(ITSP, ITFM + 1)
            for I in _r34:
                SUM1 = SUM1 + SINT_[oSINT+I]*F_[oF+I+JPS*s1F]
                SUM2 = SUM2 + SINT_[oSINT+I]*F_[oF+I+JPF*s1F]
            else: I = _r34.start + len(_r34)*_r34.step
            SUM = SUM + WPS*SUM1 + WPF*SUM2
            PERTRB_[oPERTRB] = SUM/HNE
            for J in range(1, NP1 + 1):
                _r35 = range(1, MP1 + 1)
                for I in _r35:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - PERTRB_[oPERTRB]
                else: I = _r35.start + len(_r35)*_r35.step
            _p1 = 176
        if _p1 == 176:
            _r36 = range(ITS, ITF + 1)
            for I in _r36:
                CF = DPHI2*SINT_[oSINT+I]*SINT_[oSINT+I]
                for J in range(JPS, JPF + 1):
                    F_[oF+I+J*s1F] = CF*F_[oF+I+J*s1F]
            else: I = _r36.start + len(_r36)*_r36.step
            genbun(_NBDCND, ([NUNK], 0), ([1], 0), ([MUNK], 0), (AM_, oAM+ITS), (BM_, oBM+ITS), (CM_, oCM+ITS), _IDIMF, (F_, oF+ITS+JPS*s1F), (IERROR_, 0), _D)
            _t37 = ISING
            if _t37 <= 0:
                _p1 = 186
                continue
            _p1 = 179
            continue
        if _p1 == 179:
            _t38 = INP
            if _t38 <= 0:
                _p1 = 183
                continue
            _p1 = 180
            continue
        if _p1 == 180:
            _t39 = ISP
            if _t39 <= 0:
                _p1 = 181
                continue
            _p1 = 186
            continue
        if _p1 == 181:
            for J in range(1, NP1 + 1):
                F_[oF+J*s1F+1] = 0.0
            _p1 = 209
            continue
        if _p1 == 183:
            _t40 = ISP
            if _t40 <= 0:
                _p1 = 186
                continue
            _p1 = 184
            continue
        if _p1 == 184:
            for J in range(1, NP1 + 1):
                F_[oF+M+J*s1F+1] = 0.0
            _p1 = 209
            continue
        if _p1 == 186:
            _t41 = INP
            if _t41 <= 0:
                _p1 = 193
                continue
            _p1 = 187
            continue
        if _p1 == 187:
            SUM = WPS*F_[oF+ITS+JPS*s1F] + WPF*F_[oF+ITS+JPF*s1F]
            for J in range(JPSP, JPFM + 1):
                SUM = SUM + F_[oF+ITS+J*s1F]
            DFN = CP*SUM
            DNN = CP*((WPS + WPF + FJJ)*(SN_[oSN+2] - 1.0)) + ELMBDA
            DSN = CP*(WPS + WPF + FJJ)*SN_[oSN+M]
            _t42 = ISP
            if _t42 <= 0:
                _p1 = 189
                continue
            _p1 = 194
            continue
        if _p1 == 189:
            CNP = (F_[oF+s1F+1] - DFN)/DNN
            _r43 = range(ITS, ITF + 1)
            for I in _r43:
                HLD = CNP*SN_[oSN+I]
                for J in range(JPS, JPF + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + HLD
            else: I = _r43.start + len(_r43)*_r43.step
            for J in range(1, NP1 + 1):
                F_[oF+J*s1F+1] = CNP
            _p1 = 209
            continue
        if _p1 == 193:
            _t44 = ISP
            if _t44 <= 0:
                _p1 = 209
                continue
            _p1 = 194
            continue
        if _p1 == 194:
            SUM = WPS*F_[oF+ITF+JPS*s1F] + WPF*F_[oF+ITF+JPF*s1F]
            for J in range(JPSP, JPFM + 1):
                SUM = SUM + F_[oF+ITF+J*s1F]
            DFS = CP*SUM
            DSS = CP*((WPS + WPF + FJJ)*(SS_[oSS+M] - 1.0)) + ELMBDA
            DNS = CP*(WPS + WPF + FJJ)*SS_[oSS+2]
            _t45 = INP
            if _t45 <= 0:
                _p1 = 196
                continue
            _p1 = 200
            continue
        if _p1 == 196:
            CSP = (F_[oF+M+s1F+1] - DFS)/DSS
            _r46 = range(ITS, ITF + 1)
            for I in _r46:
                HLD = CSP*SS_[oSS+I]
                for J in range(JPS, JPF + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + HLD
            else: I = _r46.start + len(_r46)*_r46.step
            for J in range(1, NP1 + 1):
                F_[oF+M+J*s1F+1] = CSP
            _p1 = 209
            continue
        if _p1 == 200:
            RTN = F_[oF+s1F+1] - DFN
            RTS = F_[oF+M+s1F+1] - DFS
            _t47 = ISING
            if _t47 <= 0:
                _p1 = 202
                continue
            _p1 = 201
            continue
        if _p1 == 201:
            CSP = 0.0
            CNP = RTN/DNN
            _p1 = 205
            continue
        if _p1 == 202:
            _t48 = abs(DNN) - abs(DSN)
            if _t48 <= 0:
                _p1 = 204
                continue
            _p1 = 203
            continue
        if _p1 == 203:
            DEN = DSS - DNS*DSN/DNN
            RTS = RTS - RTN*DSN/DNN
            CSP = RTS/DEN
            CNP = (RTN - CSP*DNS)/DNN
            _p1 = 205
            continue
        if _p1 == 204:
            DEN = DNS - DSS*DNN/DSN
            RTN = RTN - RTS*DNN/DSN
            CSP = RTN/DEN
            CNP = (RTS - DSS*CSP)/DSN
            _p1 = 205
        if _p1 == 205:
            _r49 = range(ITS, ITF + 1)
            for I in _r49:
                HLD = CNP*SN_[oSN+I] + CSP*SS_[oSS+I]
                for J in range(JPS, JPF + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + HLD
            else: I = _r49.start + len(_r49)*_r49.step
            for J in range(1, NP1 + 1):
                F_[oF+J*s1F+1] = CNP
                F_[oF+M+J*s1F+1] = CSP
            _p1 = 209
        if _p1 == 209:
            _t50 = NBDCND
            if _t50 < 0:
                _p1 = 212
                continue
            if _t50 == 0:
                _p1 = 210
                continue
            _p1 = 212
            continue
        if _p1 == 210:
            _r51 = range(1, MP1 + 1)
            for I in _r51:
                F_[oF+I+(JPF + 1)*s1F] = F_[oF+I+JPS*s1F]
            else: I = _r51.start + len(_r51)*_r51.step
            _p1 = 212
        if _p1 == 212:
            return
        break
