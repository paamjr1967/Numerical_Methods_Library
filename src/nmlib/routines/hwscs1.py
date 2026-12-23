from .._rt import cos, sin
from .blktri import blktri

def hwscs1(_INTL, _TS, _TF, _M, _MBDCND, _BDTS, _BDTF, _RS, _RF, _N, _NBDCND, _BDRS, _BDRF, _ELMBDA, _F, _IDIMF, _PERTRB, _W, _S, _AN, _BN, _CN, _R, _AM, _BM, _CM, _SINT, _BMH):
    """Subsidiary to HWSCSP"""
    INTL = _INTL[0][_INTL[1]]
    TS = _TS[0][_TS[1]]
    TF = _TF[0][_TF[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    RS = _RS[0][_RS[1]]
    RF = _RF[0][_RF[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    IDIMF = _IDIMF[0][_IDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    MUNK_ = [0]
    IERROR_ = [0]
    MP1 = I = NP1 = J = MP = NP = ITS = ITF = ITSP = ITFM = ICTR = JRS = 0
    L = JRF = JRSP = JRFM = NUNK = ISING = IFLG = 0
    DTH = TDT = HDTH = SDTS = THETA = T1 = DR = HDR = TDR = DR2 = CZR = AT = 0.0
    CT = WTS = WTF = AR = WTNM = YPS = CR = WRS = WRF = WRZ = SUM = R2 = 0.0
    HNE = YHLD = RS2 = RF2 = RSQ = XP = YPH = XPS = 0.0
    BDTS_, oBDTS_ = _BDTS
    oBDTS = oBDTS_ - 1
    BDTF_, oBDTF_ = _BDTF
    oBDTF = oBDTF_ - 1
    BDRS_, oBDRS_ = _BDRS
    oBDRS = oBDRS_ - 1
    BDRF_, oBDRF_ = _BDRF
    oBDRF = oBDRF_ - 1
    F_, oF_ = _F
    s1F = IDIMF
    oF = oF_ - s1F - 1
    W_, oW_ = _W
    oW = oW_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    AN_, oAN_ = _AN
    oAN = oAN_ - 1
    BN_, oBN_ = _BN
    oBN = oBN_ - 1
    CN_, oCN_ = _CN
    oCN = oCN_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    AM_, oAM_ = _AM
    oAM = oAM_ - 1
    BM_, oBM_ = _BM
    oBM = oBM_ - 1
    CM_, oCM_ = _CM
    oCM = oCM_ - 1
    SINT_, oSINT_ = _SINT
    oSINT = oSINT_ - 1
    BMH_, oBMH_ = _BMH
    oBMH = oBMH_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            MP1 = M + 1
            DTH = (TF - TS)/M
            TDT = DTH + DTH
            HDTH = DTH/2.0
            SDTS = 1.0/(DTH*DTH)
            for I in range(1, MP1 + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        THETA = TS + (I - 1)*DTH
                        SINT_[oSINT+I] = sin(THETA)
                        _t3 = SINT_[oSINT+I]
                        if _t3 < 0:
                            _p2 = 101
                            continue
                        if _t3 == 0:
                            _j = 102
                            break
                        _p2 = 101
                        continue
                    if _p2 == 101:
                        T1 = SDTS/SINT_[oSINT+I]
                        AM_[oAM+I] = T1*sin(THETA - HDTH)
                        CM_[oCM+I] = T1*sin(THETA + HDTH)
                        BM_[oBM+I] = -(AM_[oAM+I] + CM_[oCM+I])
                    break
                if _j:
                    _j = 0; continue
            NP1 = N + 1
            DR = (RF - RS)/N
            HDR = DR/2.0
            TDR = DR + DR
            DR2 = DR*DR
            CZR = 6.0*DTH/(DR2*(cos(TS) - cos(TF)))
            for J in range(1, NP1 + 1):
                R_[oR+J] = RS + (J - 1)*DR
                AN_[oAN+J] = (R_[oR+J] - HDR)**2/DR2
                CN_[oCN+J] = (R_[oR+J] + HDR)**2/DR2
                BN_[oBN+J] = -(AN_[oAN+J] + CN_[oCN+J])
            MP = 1
            NP = 1
            _t4 = MBDCND
            if _t4 == 1:
                _p1 = 104
                continue
            if _t4 == 2:
                _p1 = 104
                continue
            if _t4 == 3:
                _p1 = 105
                continue
            if _t4 == 4:
                _p1 = 105
                continue
            if _t4 == 5:
                _p1 = 106
                continue
            if _t4 == 6:
                _p1 = 106
                continue
            if _t4 == 7:
                _p1 = 104
                continue
            if _t4 == 8:
                _p1 = 105
                continue
            if _t4 == 9:
                _p1 = 106
                continue
            _p1 = 104
        if _p1 == 104:
            AT = AM_[oAM+2]
            ITS = 2
            _p1 = 107
            continue
        if _p1 == 105:
            AT = AM_[oAM+1]
            ITS = 1
            CM_[oCM+1] = CM_[oCM+1] + AM_[oAM+1]
            _p1 = 107
            continue
        if _p1 == 106:
            ITS = 1
            BM_[oBM+1] = -(4.0*SDTS)
            CM_[oCM+1] = -BM_[oBM+1]
            _p1 = 107
        if _p1 == 107:
            _t5 = MBDCND
            if _t5 == 1:
                _p1 = 108
                continue
            if _t5 == 2:
                _p1 = 109
                continue
            if _t5 == 3:
                _p1 = 109
                continue
            if _t5 == 4:
                _p1 = 108
                continue
            if _t5 == 5:
                _p1 = 108
                continue
            if _t5 == 6:
                _p1 = 109
                continue
            if _t5 == 7:
                _p1 = 110
                continue
            if _t5 == 8:
                _p1 = 110
                continue
            if _t5 == 9:
                _p1 = 110
                continue
            _p1 = 108
        if _p1 == 108:
            CT = CM_[oCM+M]
            ITF = M
            _p1 = 111
            continue
        if _p1 == 109:
            CT = CM_[oCM+M+1]
            AM_[oAM+M+1] = AM_[oAM+M+1] + CM_[oCM+M+1]
            ITF = M + 1
            _p1 = 111
            continue
        if _p1 == 110:
            ITF = M + 1
            AM_[oAM+M+1] = 4.0*SDTS
            BM_[oBM+M+1] = -AM_[oAM+M+1]
            _p1 = 111
        if _p1 == 111:
            WTS = SINT_[oSINT+ITS+1]*AM_[oAM+ITS+1]/CM_[oCM+ITS]
            WTF = SINT_[oSINT+ITF-1]*CM_[oCM+ITF-1]/AM_[oAM+ITF]
            ITSP = ITS + 1
            ITFM = ITF - 1
            ICTR = 0
            _t6 = NBDCND
            if _t6 == 1:
                _p1 = 112
                continue
            if _t6 == 2:
                _p1 = 112
                continue
            if _t6 == 3:
                _p1 = 113
                continue
            if _t6 == 4:
                _p1 = 113
                continue
            if _t6 == 5:
                _p1 = 114
                continue
            if _t6 == 6:
                _p1 = 114
                continue
            _p1 = 112
        if _p1 == 112:
            AR = AN_[oAN+2]
            JRS = 2
            _p1 = 118
            continue
        if _p1 == 113:
            AR = AN_[oAN+1]
            JRS = 1
            CN_[oCN+1] = CN_[oCN+1] + AN_[oAN+1]
            _p1 = 118
            continue
        if _p1 == 114:
            JRS = 2
            ICTR = 1
            S_[oS+N] = AN_[oAN+N]/BN_[oBN+N]
            for J in range(3, N + 1):
                L = N - J + 2
                S_[oS+L] = AN_[oAN+L]/(BN_[oBN+L] - CN_[oCN+L]*S_[oS+L+1])
            S_[oS+2] = -S_[oS+2]
            for J in range(3, N + 1):
                S_[oS+J] = -(S_[oS+J]*S_[oS+J-1])
            WTNM = WTS + WTF
            for I in range(ITSP, ITFM + 1):
                WTNM = WTNM + SINT_[oSINT+I]
            YPS = CZR*WTNM*(S_[oS+2] - 1.0)
            _p1 = 118
        if _p1 == 118:
            _t7 = NBDCND
            if _t7 == 1:
                _p1 = 119
                continue
            if _t7 == 2:
                _p1 = 120
                continue
            if _t7 == 3:
                _p1 = 120
                continue
            if _t7 == 4:
                _p1 = 119
                continue
            if _t7 == 5:
                _p1 = 119
                continue
            if _t7 == 6:
                _p1 = 120
                continue
            _p1 = 119
        if _p1 == 119:
            CR = CN_[oCN+N]
            JRF = N
            _p1 = 121
            continue
        if _p1 == 120:
            CR = CN_[oCN+N+1]
            AN_[oAN+N+1] = AN_[oAN+N+1] + CN_[oCN+N+1]
            JRF = N + 1
            _p1 = 121
        if _p1 == 121:
            WRS = AN_[oAN+JRS+1]*R_[oR+JRS]**2/CN_[oCN+JRS]
            WRF = CN_[oCN+JRF-1]*R_[oR+JRF]**2/AN_[oAN+JRF]
            WRZ = AN_[oAN+JRS]/CZR
            JRSP = JRS + 1
            JRFM = JRF - 1
            MUNK_[0] = ITF - ITS + 1
            NUNK = JRF - JRS + 1
            for I in range(ITS, ITF + 1):
                BMH_[oBMH+I] = BM_[oBM+I]
            ISING = 0
            _t8 = NBDCND
            if _t8 == 1:
                _p1 = 132
                continue
            if _t8 == 2:
                _p1 = 132
                continue
            if _t8 == 3:
                _p1 = 123
                continue
            if _t8 == 4:
                _p1 = 132
                continue
            if _t8 == 5:
                _p1 = 132
                continue
            if _t8 == 6:
                _p1 = 123
                continue
            _p1 = 123
        if _p1 == 123:
            _t9 = MBDCND
            if _t9 == 1:
                _p1 = 132
                continue
            if _t9 == 2:
                _p1 = 132
                continue
            if _t9 == 3:
                _p1 = 124
                continue
            if _t9 == 4:
                _p1 = 132
                continue
            if _t9 == 5:
                _p1 = 132
                continue
            if _t9 == 6:
                _p1 = 124
                continue
            if _t9 == 7:
                _p1 = 132
                continue
            if _t9 == 8:
                _p1 = 124
                continue
            if _t9 == 9:
                _p1 = 124
                continue
            _p1 = 124
        if _p1 == 124:
            _t10 = ELMBDA
            if _t10 < 0:
                _p1 = 132
                continue
            _p1 = 125
            continue
        if _p1 == 125:
            ISING = 1
            SUM = WTS*WRS + WTS*WRF + WTF*WRS + WTF*WRF
            _t11 = ICTR
            if _t11 < 0:
                _p1 = 126
                continue
            if _t11 == 0:
                _p1 = 127
                continue
            _p1 = 126
            continue
        if _p1 == 126:
            SUM = SUM + WRZ
            _p1 = 127
        if _p1 == 127:
            for J in range(JRSP, JRFM + 1):
                R2 = R_[oR+J]**2
                for I in range(ITSP, ITFM + 1):
                    SUM = SUM + R2*SINT_[oSINT+I]
            for J in range(JRSP, JRFM + 1):
                SUM = SUM + (WTS + WTF)*R_[oR+J]**2
            for I in range(ITSP, ITFM + 1):
                SUM = SUM + (WRS + WRF)*SINT_[oSINT+I]
            HNE = SUM
            _p1 = 132
        if _p1 == 132:
            _t12 = MBDCND
            if _t12 == 1:
                _p1 = 133
                continue
            if _t12 == 2:
                _p1 = 133
                continue
            if _t12 == 3:
                _p1 = 133
                continue
            if _t12 == 4:
                _p1 = 133
                continue
            if _t12 == 5:
                _p1 = 134
                continue
            if _t12 == 6:
                _p1 = 134
                continue
            if _t12 == 7:
                _p1 = 133
                continue
            if _t12 == 8:
                _p1 = 133
                continue
            if _t12 == 9:
                _p1 = 134
                continue
            _p1 = 133
        if _p1 == 133:
            BM_[oBM+ITS] = BMH_[oBMH+ITS] + ELMBDA/SINT_[oSINT+ITS]**2
            _p1 = 134
        if _p1 == 134:
            _t13 = MBDCND
            if _t13 == 1:
                _p1 = 135
                continue
            if _t13 == 2:
                _p1 = 135
                continue
            if _t13 == 3:
                _p1 = 135
                continue
            if _t13 == 4:
                _p1 = 135
                continue
            if _t13 == 5:
                _p1 = 135
                continue
            if _t13 == 6:
                _p1 = 135
                continue
            if _t13 == 7:
                _p1 = 136
                continue
            if _t13 == 8:
                _p1 = 136
                continue
            if _t13 == 9:
                _p1 = 136
                continue
            _p1 = 135
        if _p1 == 135:
            BM_[oBM+ITF] = BMH_[oBMH+ITF] + ELMBDA/SINT_[oSINT+ITF]**2
            _p1 = 136
        if _p1 == 136:
            for I in range(ITSP, ITFM + 1):
                BM_[oBM+I] = BMH_[oBMH+I] + ELMBDA/SINT_[oSINT+I]**2
            _t14 = MBDCND
            if _t14 == 1:
                _p1 = 138
                continue
            if _t14 == 2:
                _p1 = 138
                continue
            if _t14 == 3:
                _p1 = 140
                continue
            if _t14 == 4:
                _p1 = 140
                continue
            if _t14 == 5:
                _p1 = 142
                continue
            if _t14 == 6:
                _p1 = 142
                continue
            if _t14 == 7:
                _p1 = 138
                continue
            if _t14 == 8:
                _p1 = 140
                continue
            if _t14 == 9:
                _p1 = 142
                continue
            _p1 = 138
        if _p1 == 138:
            for J in range(JRS, JRF + 1):
                F_[oF+J*s1F+2] = F_[oF+J*s1F+2] - AT*F_[oF+J*s1F+1]/R_[oR+J]**2
            _p1 = 142
            continue
        if _p1 == 140:
            for J in range(JRS, JRF + 1):
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + TDT*BDTS_[oBDTS+J]*AT/R_[oR+J]**2
            _p1 = 142
        if _p1 == 142:
            _t15 = MBDCND
            if _t15 == 1:
                _p1 = 143
                continue
            if _t15 == 2:
                _p1 = 145
                continue
            if _t15 == 3:
                _p1 = 145
                continue
            if _t15 == 4:
                _p1 = 143
                continue
            if _t15 == 5:
                _p1 = 143
                continue
            if _t15 == 6:
                _p1 = 145
                continue
            if _t15 == 7:
                _p1 = 147
                continue
            if _t15 == 8:
                _p1 = 147
                continue
            if _t15 == 9:
                _p1 = 147
                continue
            _p1 = 143
        if _p1 == 143:
            for J in range(JRS, JRF + 1):
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - CT*F_[oF+M+J*s1F+1]/R_[oR+J]**2
            _p1 = 147
            continue
        if _p1 == 145:
            for J in range(JRS, JRF + 1):
                F_[oF+M+J*s1F+1] = F_[oF+M+J*s1F+1] - TDT*BDTF_[oBDTF+J]*CT/R_[oR+J]**2
            _p1 = 147
        if _p1 == 147:
            _t16 = NBDCND
            if _t16 == 1:
                _p1 = 151
                continue
            if _t16 == 2:
                _p1 = 151
                continue
            if _t16 == 3:
                _p1 = 153
                continue
            if _t16 == 4:
                _p1 = 153
                continue
            if _t16 == 5:
                _p1 = 148
                continue
            if _t16 == 6:
                _p1 = 148
                continue
            _p1 = 148
        if _p1 == 148:
            _t17 = MBDCND - 3
            if _t17 < 0:
                _p1 = 155
                continue
            if _t17 == 0:
                _p1 = 149
                continue
            _p1 = 155
            continue
        if _p1 == 149:
            YHLD = F_[oF+ITS+s1F] - CZR/TDT*(sin(TF)*BDTF_[oBDTF+2] - sin(TS)*BDTS_[oBDTS+2])
            for I in range(1, MP1 + 1):
                F_[oF+I+s1F] = YHLD
            _p1 = 155
            continue
        if _p1 == 151:
            RS2 = (RS + DR)**2
            for I in range(ITS, ITF + 1):
                F_[oF+I+2*s1F] = F_[oF+I+2*s1F] - AR*F_[oF+I+s1F]/RS2
            _p1 = 155
            continue
        if _p1 == 153:
            for I in range(ITS, ITF + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] + TDR*BDRS_[oBDRS+I]*AR/(RS*RS)
            _p1 = 155
        if _p1 == 155:
            _t18 = NBDCND
            if _t18 == 1:
                _p1 = 156
                continue
            if _t18 == 2:
                _p1 = 158
                continue
            if _t18 == 3:
                _p1 = 158
                continue
            if _t18 == 4:
                _p1 = 156
                continue
            if _t18 == 5:
                _p1 = 156
                continue
            if _t18 == 6:
                _p1 = 158
                continue
            _p1 = 156
        if _p1 == 156:
            RF2 = (RF - DR)**2
            for I in range(ITS, ITF + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - CR*F_[oF+I+(N + 1)*s1F]/RF2
            _p1 = 160
            continue
        if _p1 == 158:
            for I in range(ITS, ITF + 1):
                F_[oF+I+(N + 1)*s1F] = F_[oF+I+(N + 1)*s1F] - TDR*BDRF_[oBDRF+I]*CR/(RF*RF)
            _p1 = 160
        if _p1 == 160:
            PERTRB_[oPERTRB] = 0.0
            _t19 = ISING
            if _t19 < 0:
                _p1 = 161
                continue
            if _t19 == 0:
                _p1 = 170
                continue
            _p1 = 161
            continue
        if _p1 == 161:
            SUM = WTS*WRS*F_[oF+ITS+JRS*s1F] + WTS*WRF*F_[oF+ITS+JRF*s1F] + WTF*WRS*F_[oF+ITF+JRS*s1F] + WTF*WRF*F_[oF+ITF+JRF*s1F]
            _t20 = ICTR
            if _t20 < 0:
                _p1 = 162
                continue
            if _t20 == 0:
                _p1 = 163
                continue
            _p1 = 162
            continue
        if _p1 == 162:
            SUM = SUM + WRZ*F_[oF+ITS+s1F]
            _p1 = 163
        if _p1 == 163:
            for J in range(JRSP, JRFM + 1):
                R2 = R_[oR+J]**2
                for I in range(ITSP, ITFM + 1):
                    SUM = SUM + R2*SINT_[oSINT+I]*F_[oF+I+J*s1F]
            for J in range(JRSP, JRFM + 1):
                SUM = SUM + R_[oR+J]**2*(WTS*F_[oF+ITS+J*s1F] + WTF*F_[oF+ITF+J*s1F])
            for I in range(ITSP, ITFM + 1):
                SUM = SUM + SINT_[oSINT+I]*(WRS*F_[oF+I+JRS*s1F] + WRF*F_[oF+I+JRF*s1F])
            PERTRB_[oPERTRB] = SUM/HNE
            for J in range(1, NP1 + 1):
                for I in range(1, MP1 + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - PERTRB_[oPERTRB]
            _p1 = 170
        if _p1 == 170:
            for J in range(JRS, JRF + 1):
                RSQ = R_[oR+J]**2
                for I in range(ITS, ITF + 1):
                    F_[oF+I+J*s1F] = RSQ*F_[oF+I+J*s1F]
            IFLG = INTL
            while True:
                blktri(([IFLG], 0), ([NP], 0), ([NUNK], 0), (AN_, oAN+JRS), (BN_, oBN+JRS), (CN_, oCN+JRS), ([MP], 0), (MUNK_, 0), (AM_, oAM+ITS), (BM_, oBM+ITS), (CM_, oCM+ITS), _IDIMF, (F_, oF+ITS+JRS*s1F), (IERROR_, 0), _W)
                IFLG = IFLG + 1
                _t21 = IFLG - 1
                if _t21 < 0:
                    _p1 = 174
                    _j = 174
                    break
                if _t21 == 0:
                    continue
                _p1 = 174
                _j = 174
                break
            if _j:
                _j = 0; continue
            _p1 = 174
        if _p1 == 174:
            _t22 = NBDCND
            if _t22 < 0:
                _p1 = 177
                continue
            if _t22 == 0:
                _p1 = 175
                continue
            _p1 = 177
            continue
        if _p1 == 175:
            for I in range(1, MP1 + 1):
                F_[oF+I+(JRF + 1)*s1F] = F_[oF+I+JRS*s1F]
            _p1 = 177
        if _p1 == 177:
            _t23 = MBDCND
            if _t23 < 0:
                _p1 = 180
                continue
            if _t23 == 0:
                _p1 = 178
                continue
            _p1 = 180
            continue
        if _p1 == 178:
            for J in range(1, NP1 + 1):
                F_[oF+ITF+J*s1F+1] = F_[oF+ITS+J*s1F]
            _p1 = 180
        if _p1 == 180:
            XP = 0.0
            _t24 = ICTR
            if _t24 < 0:
                _p1 = 181
                continue
            if _t24 == 0:
                _p1 = 188
                continue
            _p1 = 181
            continue
        if _p1 == 181:
            _t25 = ISING
            if _t25 < 0:
                _p1 = 186
                continue
            if _t25 == 0:
                _p1 = 182
                continue
            _p1 = 186
            continue
        if _p1 == 182:
            SUM = WTS*F_[oF+ITS+2*s1F] + WTF*F_[oF+ITF+2*s1F]
            for I in range(ITSP, ITFM + 1):
                SUM = SUM + SINT_[oSINT+I]*F_[oF+I+2*s1F]
            YPH = CZR*SUM
            XP = (F_[oF+ITS+s1F] - YPH)/YPS
            for J in range(JRS, JRF + 1):
                XPS = XP*S_[oS+J]
                for I in range(ITS, ITF + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + XPS
            _p1 = 186
        if _p1 == 186:
            for I in range(1, MP1 + 1):
                F_[oF+I+s1F] = XP
            _p1 = 188
        if _p1 == 188:
            return
        break
