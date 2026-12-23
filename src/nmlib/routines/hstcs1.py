from .._rt import cos, sin
from .blktri import blktri

def hstcs1(_INTL, _A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERR1, _AM, _BM, _CM, _AN, _BN, _CN, _SNTH, _RSQ, _WRK):
    """Subsidiary to HSTCSP"""
    INTL = _INTL[0][_INTL[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    M_, oM = _M
    MBDCND = _MBDCND[0][_MBDCND[1]]
    C = _C[0][_C[1]]
    D = _D[0][_D[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    IDIMF = _IDIMF[0][_IDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERR1_, oIERR1 = _IERR1
    DTH = DTHSQ = DR = X = Y = A2 = A1 = A3 = 0.0
    I = J = ISW = NB = 0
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
    AM_, oAM_ = _AM
    oAM = oAM_ - 1
    BM_, oBM_ = _BM
    oBM = oBM_ - 1
    CM_, oCM_ = _CM
    oCM = oCM_ - 1
    AN_, oAN_ = _AN
    oAN = oAN_ - 1
    BN_, oBN_ = _BN
    oBN = oBN_ - 1
    CN_, oCN_ = _CN
    oCN = oCN_ - 1
    SNTH_, oSNTH_ = _SNTH
    oSNTH = oSNTH_ - 1
    RSQ_, oRSQ_ = _RSQ
    oRSQ = oRSQ_ - 1
    WRK_, oWRK_ = _WRK
    oWRK = oWRK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            DTH = (B - A)/M_[oM]
            DTHSQ = DTH*DTH
            for I in range(1, M_[oM] + 1):
                SNTH_[oSNTH+I] = sin(A + (I - 0.5)*DTH)
            DR = (D - C)/N
            for J in range(1, N + 1):
                RSQ_[oRSQ+J] = (C + (J - 0.5)*DR)**2
            for J in range(1, N + 1):
                X = RSQ_[oRSQ+J]
                for I in range(1, M_[oM] + 1):
                    F_[oF+I+J*s1F] = X*F_[oF+I+J*s1F]
            X = 1.0/(2.0*cos(DTH/2.0))
            for I in range(2, M_[oM] + 1):
                AM_[oAM+I] = (SNTH_[oSNTH+I-1] + SNTH_[oSNTH+I])*X
                CM_[oCM+I-1] = AM_[oAM+I]
            AM_[oAM+1] = sin(A)
            CM_[oCM+M_[oM]] = sin(B)
            for I in range(1, M_[oM] + 1):
                X = 1.0/SNTH_[oSNTH+I]
                Y = X/DTHSQ
                AM_[oAM+I] = AM_[oAM+I]*Y
                CM_[oCM+I] = CM_[oCM+I]*Y
                BM_[oBM+I] = ELMBDA*X*X - AM_[oAM+I] - CM_[oCM+I]
            X = C/DR
            for J in range(1, N + 1):
                AN_[oAN+J] = (X + J - 1)**2
                CN_[oCN+J] = (X + J)**2
                BN_[oBN+J] = -(AN_[oAN+J] + CN_[oCN+J])
            ISW = 1
            NB = NBDCND
            if C == 0.0 and NB == 2:
                NB = 6
            _t2 = MBDCND
            if _t2 == 1:
                _p1 = 108
                continue
            if _t2 == 2:
                _p1 = 108
                continue
            if _t2 == 3:
                _p1 = 110
                continue
            if _t2 == 4:
                _p1 = 110
                continue
            if _t2 == 5:
                _p1 = 112
                continue
            if _t2 == 6:
                _p1 = 112
                continue
            if _t2 == 7:
                _p1 = 108
                continue
            if _t2 == 8:
                _p1 = 110
                continue
            if _t2 == 9:
                _p1 = 112
                continue
            _p1 = 108
        if _p1 == 108:
            BM_[oBM+1] = BM_[oBM+1] - AM_[oAM+1]
            X = 2.0*AM_[oAM+1]
            for J in range(1, N + 1):
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] - X*BDA_[oBDA+J]
            _p1 = 112
            continue
        if _p1 == 110:
            BM_[oBM+1] = BM_[oBM+1] + AM_[oAM+1]
            X = DTH*AM_[oAM+1]
            for J in range(1, N + 1):
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + X*BDA_[oBDA+J]
            _p1 = 112
        if _p1 == 112:
            _t3 = MBDCND
            if _t3 == 1:
                _p1 = 113
                continue
            if _t3 == 2:
                _p1 = 115
                continue
            if _t3 == 3:
                _p1 = 115
                continue
            if _t3 == 4:
                _p1 = 113
                continue
            if _t3 == 5:
                _p1 = 113
                continue
            if _t3 == 6:
                _p1 = 115
                continue
            if _t3 == 7:
                _p1 = 117
                continue
            if _t3 == 8:
                _p1 = 117
                continue
            if _t3 == 9:
                _p1 = 117
                continue
            _p1 = 113
        if _p1 == 113:
            BM_[oBM+M_[oM]] = BM_[oBM+M_[oM]] - CM_[oCM+M_[oM]]
            X = 2.0*CM_[oCM+M_[oM]]
            for J in range(1, N + 1):
                F_[oF+M_[oM]+J*s1F] = F_[oF+M_[oM]+J*s1F] - X*BDB_[oBDB+J]
            _p1 = 117
            continue
        if _p1 == 115:
            BM_[oBM+M_[oM]] = BM_[oBM+M_[oM]] + CM_[oCM+M_[oM]]
            X = DTH*CM_[oCM+M_[oM]]
            for J in range(1, N + 1):
                F_[oF+M_[oM]+J*s1F] = F_[oF+M_[oM]+J*s1F] - X*BDB_[oBDB+J]
            _p1 = 117
        if _p1 == 117:
            _t4 = NB
            if _t4 == 1:
                _p1 = 118
                continue
            if _t4 == 2:
                _p1 = 118
                continue
            if _t4 == 3:
                _p1 = 120
                continue
            if _t4 == 4:
                _p1 = 120
                continue
            if _t4 == 5:
                _p1 = 122
                continue
            if _t4 == 6:
                _p1 = 122
                continue
            _p1 = 118
        if _p1 == 118:
            BN_[oBN+1] = BN_[oBN+1] - AN_[oAN+1]
            X = 2.0*AN_[oAN+1]
            for I in range(1, M_[oM] + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] - X*BDC_[oBDC+I]
            _p1 = 122
            continue
        if _p1 == 120:
            BN_[oBN+1] = BN_[oBN+1] + AN_[oAN+1]
            X = DR*AN_[oAN+1]
            for I in range(1, M_[oM] + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] + X*BDC_[oBDC+I]
            _p1 = 122
        if _p1 == 122:
            _t5 = NB
            if _t5 == 1:
                _p1 = 123
                continue
            if _t5 == 2:
                _p1 = 125
                continue
            if _t5 == 3:
                _p1 = 125
                continue
            if _t5 == 4:
                _p1 = 123
                continue
            if _t5 == 5:
                _p1 = 123
                continue
            if _t5 == 6:
                _p1 = 125
                continue
            _p1 = 123
        if _p1 == 123:
            BN_[oBN+N] = BN_[oBN+N] - CN_[oCN+N]
            X = 2.0*CN_[oCN+N]
            for I in range(1, M_[oM] + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - X*BDD_[oBDD+I]
            _p1 = 127
            continue
        if _p1 == 125:
            BN_[oBN+N] = BN_[oBN+N] + CN_[oCN+N]
            X = DR*CN_[oCN+N]
            for I in range(1, M_[oM] + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - X*BDD_[oBDD+I]
            _p1 = 127
        if _p1 == 127:
            PERTRB_[oPERTRB] = 0.0
            _t6 = MBDCND
            if _t6 == 1:
                _p1 = 137
                continue
            if _t6 == 2:
                _p1 = 137
                continue
            if _t6 == 3:
                _p1 = 128
                continue
            if _t6 == 4:
                _p1 = 137
                continue
            if _t6 == 5:
                _p1 = 137
                continue
            if _t6 == 6:
                _p1 = 128
                continue
            if _t6 == 7:
                _p1 = 137
                continue
            if _t6 == 8:
                _p1 = 128
                continue
            if _t6 == 9:
                _p1 = 128
                continue
            _p1 = 128
        if _p1 == 128:
            _t7 = NB
            if _t7 == 1:
                _p1 = 137
                continue
            if _t7 == 2:
                _p1 = 137
                continue
            if _t7 == 3:
                _p1 = 129
                continue
            if _t7 == 4:
                _p1 = 137
                continue
            if _t7 == 5:
                _p1 = 137
                continue
            if _t7 == 6:
                _p1 = 129
                continue
            _p1 = 129
        if _p1 == 129:
            _t8 = ELMBDA
            if _t8 < 0:
                _p1 = 137
                continue
            if _t8 == 0:
                _p1 = 131
                continue
            _p1 = 130
            continue
        if _p1 == 130:
            IERR1_[oIERR1] = 10
            _p1 = 137
            continue
        if _p1 == 131:
            ISW = 2
            for I in range(1, M_[oM] + 1):
                X = 0.0
                for J in range(1, N + 1):
                    X = X + F_[oF+I+J*s1F]
                PERTRB_[oPERTRB] = PERTRB_[oPERTRB] + X*SNTH_[oSNTH+I]
            X = 0.0
            for J in range(1, N + 1):
                X = X + RSQ_[oRSQ+J]
            PERTRB_[oPERTRB] = 2.0*(PERTRB_[oPERTRB]*sin(DTH/2.0))/(X*(cos(A) - cos(B)))
            for J in range(1, N + 1):
                X = RSQ_[oRSQ+J]*PERTRB_[oPERTRB]
                for I in range(1, M_[oM] + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - X
            _p1 = 137
        if _p1 == 137:
            A2 = 0.0
            for I in range(1, M_[oM] + 1):
                A2 = A2 + F_[oF+I+s1F]
            A2 = A2/RSQ_[oRSQ+1]
            if INTL == 0:
                blktri(([0], 0), ([1], 0), _N, _AN, _BN, _CN, ([1], 0), _M, _AM, _BM, _CM, _IDIMF, _F, _IERR1, _WRK)
            blktri(([1], 0), ([1], 0), _N, _AN, _BN, _CN, ([1], 0), _M, _AM, _BM, _CM, _IDIMF, _F, _IERR1, _WRK)
            if ISW != 2 or C != 0.0 or NBDCND != 2:
                return
            A1 = 0.0
            A3 = 0.0
            for I in range(1, M_[oM] + 1):
                A1 = A1 + SNTH_[oSNTH+I]*F_[oF+I+s1F]
                A3 = A3 + SNTH_[oSNTH+I]
            A1 = A1 + RSQ_[oRSQ+1]*A2/2.0
            if MBDCND == 3:
                A1 = A1 + (sin(B)*BDB_[oBDB+1] - sin(A)*BDA_[oBDA+1])/(2.0*(B - A))
            A1 = A1/A3
            A1 = BDC_[oBDC+1] - A1
            for I in range(1, M_[oM] + 1):
                for J in range(1, N + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] + A1
            return
        break
