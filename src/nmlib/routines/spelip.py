from .._rt import _common
from .blktri import blktri
from .chksng import chksng
from .defer import defer
from .minsol import minsol
from .orthog import orthog
from .trisp import trisp

C_SPLPCM = _common('SPLPCM', 20)

def spelip(_INTL, _IORDER, _A, _B, _M, _MBDCND, _BDA, _ALPHA, _BDB, _BETA, _C, _D, _N, _NBDCND, _BDC, _GAMA, _BDD, _XNU, _COFX, _COFY, _AN, _BN, _CN, _DN, _UN, _ZN, _AM, _BM, _CM, _DM, _UM, _ZM, _GRHS, _USOL, _IDMN, _W, _PERTRB, _IERROR):
    """Subsidiary to SEPELI"""
    INTL = _INTL[0][_INTL[1]]
    IORDER = _IORDER[0][_IORDER[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    BETA = _BETA[0][_BETA[1]]
    C = _C[0][_C[1]]
    D = _D[0][_D[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    GAMA = _GAMA[0][_GAMA[1]]
    XNU = _XNU[0][_XNU[1]]
    IDMN = _IDMN[0][_IDMN[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_, oIERROR = _IERROR
    SINGLR_ = [False]
    XI_ = [0.0]
    AI_ = [0.0]
    BI_ = [0.0]
    CI_ = [0.0]
    YJ_ = [0.0]
    DJ_ = [0.0]
    EJ_ = [0.0]
    FJ_ = [0.0]
    I = J = I1 = MP = NP = IORD = 0
    AXI = BXI = CXI = DYJ = EYJ = FYJ = AX1 = CXM = DY1 = FYN = PRTRB = 0.0
    BDA_, oBDA_ = _BDA
    oBDA = oBDA_ - 1
    BDB_, oBDB_ = _BDB
    oBDB = oBDB_ - 1
    BDC_, oBDC_ = _BDC
    oBDC = oBDC_ - 1
    BDD_, oBDD_ = _BDD
    oBDD = oBDD_ - 1
    AN_, oAN_ = _AN
    oAN = oAN_ - 1
    BN_, oBN_ = _BN
    oBN = oBN_ - 1
    CN_, oCN_ = _CN
    oCN = oCN_ - 1
    DN_, oDN_ = _DN
    oDN = oDN_ - 1
    UN_, oUN_ = _UN
    oUN = oUN_ - 1
    ZN_, oZN_ = _ZN
    oZN = oZN_ - 1
    AM_, oAM_ = _AM
    oAM = oAM_ - 1
    BM_, oBM_ = _BM
    oBM = oBM_ - 1
    CM_, oCM_ = _CM
    oCM = oCM_ - 1
    DM_, oDM_ = _DM
    oDM = oDM_ - 1
    UM_, oUM_ = _UM
    oUM = oUM_ - 1
    ZM_, oZM_ = _ZM
    oZM = oZM_ - 1
    GRHS_, oGRHS_ = _GRHS
    s1GRHS = IDMN
    oGRHS = oGRHS_ - s1GRHS - 1
    USOL_, oUSOL_ = _USOL
    s1USOL = IDMN
    oUSOL = oUSOL_ - s1USOL - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            C_SPLPCM[0] = MBDCND + 1
            C_SPLPCM[1] = NBDCND + 1
            C_SPLPCM[2] = M + 1
            C_SPLPCM[3] = N + 1
            C_SPLPCM[4] = A
            C_SPLPCM[5] = B
            C_SPLPCM[6] = C
            C_SPLPCM[7] = D
            for I in range(2, M + 1):
                for J in range(2, N + 1):
                    USOL_[oUSOL+I+J*s1USOL] = GRHS_[oGRHS+I+J*s1GRHS]
            if not (C_SPLPCM[0] == 2 or C_SPLPCM[0] == 3):
                for J in range(2, N + 1):
                    USOL_[oUSOL+J*s1USOL+1] = GRHS_[oGRHS+J*s1GRHS+1]
            if not (C_SPLPCM[0] == 2 or C_SPLPCM[0] == 5):
                for J in range(2, N + 1):
                    USOL_[oUSOL+C_SPLPCM[2]+J*s1USOL] = GRHS_[oGRHS+C_SPLPCM[2]+J*s1GRHS]
            if not (C_SPLPCM[1] == 2 or C_SPLPCM[1] == 3):
                for I in range(2, M + 1):
                    USOL_[oUSOL+I+s1USOL] = GRHS_[oGRHS+I+s1GRHS]
            if not (C_SPLPCM[1] == 2 or C_SPLPCM[1] == 5):
                for I in range(2, M + 1):
                    USOL_[oUSOL+I+C_SPLPCM[3]*s1USOL] = GRHS_[oGRHS+I+C_SPLPCM[3]*s1GRHS]
            if C_SPLPCM[0] != 2 and C_SPLPCM[0] != 3 and C_SPLPCM[1] != 2 and C_SPLPCM[1] != 3:
                USOL_[oUSOL+s1USOL+1] = GRHS_[oGRHS+s1GRHS+1]
            if C_SPLPCM[0] != 2 and C_SPLPCM[0] != 5 and C_SPLPCM[1] != 2 and C_SPLPCM[1] != 3:
                USOL_[oUSOL+C_SPLPCM[2]+s1USOL] = GRHS_[oGRHS+C_SPLPCM[2]+s1GRHS]
            if C_SPLPCM[0] != 2 and C_SPLPCM[0] != 3 and C_SPLPCM[1] != 2 and C_SPLPCM[1] != 5:
                USOL_[oUSOL+C_SPLPCM[3]*s1USOL+1] = GRHS_[oGRHS+C_SPLPCM[3]*s1GRHS+1]
            if C_SPLPCM[0] != 2 and C_SPLPCM[0] != 5 and C_SPLPCM[1] != 2 and C_SPLPCM[1] != 5:
                USOL_[oUSOL+C_SPLPCM[2]+C_SPLPCM[3]*s1USOL] = GRHS_[oGRHS+C_SPLPCM[2]+C_SPLPCM[3]*s1GRHS]
            I1 = 1
            MP = 1
            NP = 1
            if C_SPLPCM[0] == 1:
                MP = 0
            if C_SPLPCM[1] == 1:
                NP = 0
            C_SPLPCM[14] = (C_SPLPCM[5] - C_SPLPCM[4])/M
            C_SPLPCM[8] = C_SPLPCM[2] - 1
            if C_SPLPCM[0] == 2:
                C_SPLPCM[8] = C_SPLPCM[2] - 2
            if C_SPLPCM[0] == 4:
                C_SPLPCM[8] = C_SPLPCM[2]
            C_SPLPCM[15] = (C_SPLPCM[7] - C_SPLPCM[6])/N
            C_SPLPCM[9] = C_SPLPCM[3] - 1
            if C_SPLPCM[1] == 2:
                C_SPLPCM[9] = C_SPLPCM[3] - 2
            if C_SPLPCM[1] == 4:
                C_SPLPCM[9] = C_SPLPCM[3]
            C_SPLPCM[16] = 2.0*C_SPLPCM[14]**3
            C_SPLPCM[18] = C_SPLPCM[14]**4
            C_SPLPCM[17] = 2.0*C_SPLPCM[15]**3
            C_SPLPCM[19] = C_SPLPCM[15]**4
            C_SPLPCM[10] = 1
            C_SPLPCM[12] = 1
            if C_SPLPCM[0] == 2 or C_SPLPCM[0] == 3:
                C_SPLPCM[10] = 2
            if C_SPLPCM[1] == 2 or C_SPLPCM[1] == 3:
                C_SPLPCM[12] = 2
            C_SPLPCM[13] = C_SPLPCM[9] + C_SPLPCM[12] - 1
            C_SPLPCM[11] = C_SPLPCM[8] + C_SPLPCM[10] - 1
            for I in range(1, C_SPLPCM[8] + 1):
                XI_[0] = C_SPLPCM[4] + (C_SPLPCM[10] + I - 2)*C_SPLPCM[14]
                _COFX((XI_, 0), (AI_, 0), (BI_, 0), (CI_, 0))
                AXI = (AI_[0]/C_SPLPCM[14] - 0.5*BI_[0])/C_SPLPCM[14]
                BXI = -(2.0*AI_[0]/(C_SPLPCM[14]*C_SPLPCM[14])) + CI_[0]
                CXI = (AI_[0]/C_SPLPCM[14] + 0.5*BI_[0])/C_SPLPCM[14]
                AM_[oAM+I] = AXI
                BM_[oBM+I] = BXI
                CM_[oCM+I] = CXI
            for J in range(1, C_SPLPCM[9] + 1):
                YJ_[0] = C_SPLPCM[6] + (C_SPLPCM[12] + J - 2)*C_SPLPCM[15]
                _COFY((YJ_, 0), (DJ_, 0), (EJ_, 0), (FJ_, 0))
                DYJ = (DJ_[0]/C_SPLPCM[15] - 0.5*EJ_[0])/C_SPLPCM[15]
                EYJ = -(2.0*DJ_[0]/(C_SPLPCM[15]*C_SPLPCM[15])) + FJ_[0]
                FYJ = (DJ_[0]/C_SPLPCM[15] + 0.5*EJ_[0])/C_SPLPCM[15]
                AN_[oAN+J] = DYJ
                BN_[oBN+J] = EYJ
                CN_[oCN+J] = FYJ
            AX1 = AM_[oAM+1]
            CXM = CM_[oCM+C_SPLPCM[8]]
            _t2 = C_SPLPCM[0]
            if _t2 == 1:
                _p1 = 170
                continue
            if _t2 == 2:
                _p1 = 130
                continue
            if _t2 == 3:
                _p1 = 150
                continue
            if _t2 == 4:
                _p1 = 160
                continue
            if _t2 == 5:
                _p1 = 140
                continue
            _p1 = 130
        if _p1 == 130:
            AM_[oAM+1] = 0.0
            CM_[oCM+C_SPLPCM[8]] = 0.0
            _p1 = 170
            continue
        if _p1 == 140:
            AM_[oAM+1] = 0.0
            BM_[oBM+1] = BM_[oBM+1] + 2.0*ALPHA*C_SPLPCM[14]*AX1
            CM_[oCM+1] = CM_[oCM+1] + AX1
            CM_[oCM+C_SPLPCM[8]] = 0.0
            _p1 = 170
            continue
        if _p1 == 150:
            AM_[oAM+1] = 0.0
            AM_[oAM+C_SPLPCM[8]] = AM_[oAM+C_SPLPCM[8]] + CXM
            BM_[oBM+C_SPLPCM[8]] = BM_[oBM+C_SPLPCM[8]] - 2.0*BETA*C_SPLPCM[14]*CXM
            CM_[oCM+C_SPLPCM[8]] = 0.0
            _p1 = 170
            continue
        if _p1 == 160:
            AM_[oAM+1] = 0.0
            BM_[oBM+1] = BM_[oBM+1] + 2.0*C_SPLPCM[14]*ALPHA*AX1
            CM_[oCM+1] = CM_[oCM+1] + AX1
            AM_[oAM+C_SPLPCM[8]] = AM_[oAM+C_SPLPCM[8]] + CXM
            BM_[oBM+C_SPLPCM[8]] = BM_[oBM+C_SPLPCM[8]] - 2.0*C_SPLPCM[14]*BETA*CXM
            CM_[oCM+C_SPLPCM[8]] = 0.0
            _p1 = 170
        if _p1 == 170:
            DY1 = AN_[oAN+1]
            FYN = CN_[oCN+C_SPLPCM[9]]
            _t3 = C_SPLPCM[1]
            if _t3 == 1:
                _p1 = 220
                continue
            if _t3 == 2:
                _p1 = 180
                continue
            if _t3 == 3:
                _p1 = 200
                continue
            if _t3 == 4:
                _p1 = 210
                continue
            if _t3 == 5:
                _p1 = 190
                continue
            _p1 = 180
        if _p1 == 180:
            AN_[oAN+1] = 0.0
            CN_[oCN+C_SPLPCM[9]] = 0.0
            _p1 = 220
            continue
        if _p1 == 190:
            AN_[oAN+1] = 0.0
            BN_[oBN+1] = BN_[oBN+1] + 2.0*C_SPLPCM[15]*GAMA*DY1
            CN_[oCN+1] = CN_[oCN+1] + DY1
            CN_[oCN+C_SPLPCM[9]] = 0.0
            _p1 = 220
            continue
        if _p1 == 200:
            AN_[oAN+1] = 0.0
            AN_[oAN+C_SPLPCM[9]] = AN_[oAN+C_SPLPCM[9]] + FYN
            BN_[oBN+C_SPLPCM[9]] = BN_[oBN+C_SPLPCM[9]] - 2.0*C_SPLPCM[15]*XNU*FYN
            CN_[oCN+C_SPLPCM[9]] = 0.0
            _p1 = 220
            continue
        if _p1 == 210:
            AN_[oAN+1] = 0.0
            BN_[oBN+1] = BN_[oBN+1] + 2.0*C_SPLPCM[15]*GAMA*DY1
            CN_[oCN+1] = CN_[oCN+1] + DY1
            AN_[oAN+C_SPLPCM[9]] = AN_[oAN+C_SPLPCM[9]] + FYN
            BN_[oBN+C_SPLPCM[9]] = BN_[oBN+C_SPLPCM[9]] - 2.0*C_SPLPCM[15]*XNU*FYN
            CN_[oCN+C_SPLPCM[9]] = 0.0
            _p1 = 220
        if _p1 == 220:
            if C_SPLPCM[0] != 1:
                for J in range(C_SPLPCM[12], C_SPLPCM[13] + 1):
                    if not (C_SPLPCM[0] != 2 and C_SPLPCM[0] != 3):
                        USOL_[oUSOL+C_SPLPCM[10]+J*s1USOL] = USOL_[oUSOL+C_SPLPCM[10]+J*s1USOL] - AX1*USOL_[oUSOL+J*s1USOL+1]
                    else:
                        USOL_[oUSOL+C_SPLPCM[10]+J*s1USOL] = USOL_[oUSOL+C_SPLPCM[10]+J*s1USOL] + 2.0*C_SPLPCM[14]*AX1*BDA_[oBDA+J]
                    if not (C_SPLPCM[0] != 2 and C_SPLPCM[0] != 5):
                        USOL_[oUSOL+C_SPLPCM[11]+J*s1USOL] = USOL_[oUSOL+C_SPLPCM[11]+J*s1USOL] - CXM*USOL_[oUSOL+C_SPLPCM[2]+J*s1USOL]
                    else:
                        USOL_[oUSOL+C_SPLPCM[11]+J*s1USOL] = USOL_[oUSOL+C_SPLPCM[11]+J*s1USOL] - 2.0*C_SPLPCM[14]*CXM*BDB_[oBDB+J]
            if C_SPLPCM[1] != 1:
                for I in range(C_SPLPCM[10], C_SPLPCM[11] + 1):
                    if not (C_SPLPCM[1] != 2 and C_SPLPCM[1] != 3):
                        USOL_[oUSOL+I+C_SPLPCM[12]*s1USOL] = USOL_[oUSOL+I+C_SPLPCM[12]*s1USOL] - DY1*USOL_[oUSOL+I+s1USOL]
                    else:
                        USOL_[oUSOL+I+C_SPLPCM[12]*s1USOL] = USOL_[oUSOL+I+C_SPLPCM[12]*s1USOL] + 2.0*C_SPLPCM[15]*DY1*BDC_[oBDC+I]
                    if not (C_SPLPCM[1] != 2 and C_SPLPCM[1] != 5):
                        USOL_[oUSOL+I+C_SPLPCM[13]*s1USOL] = USOL_[oUSOL+I+C_SPLPCM[13]*s1USOL] - FYN*USOL_[oUSOL+I+C_SPLPCM[3]*s1USOL]
                    else:
                        USOL_[oUSOL+I+C_SPLPCM[13]*s1USOL] = USOL_[oUSOL+I+C_SPLPCM[13]*s1USOL] - 2.0*C_SPLPCM[15]*FYN*BDD_[oBDD+I]
            if IORDER == 4:
                for J in range(C_SPLPCM[12], C_SPLPCM[13] + 1):
                    GRHS_[oGRHS+C_SPLPCM[10]+J*s1GRHS] = USOL_[oUSOL+C_SPLPCM[10]+J*s1USOL]
                    GRHS_[oGRHS+C_SPLPCM[11]+J*s1GRHS] = USOL_[oUSOL+C_SPLPCM[11]+J*s1USOL]
                for I in range(C_SPLPCM[10], C_SPLPCM[11] + 1):
                    GRHS_[oGRHS+I+C_SPLPCM[12]*s1GRHS] = USOL_[oUSOL+I+C_SPLPCM[12]*s1USOL]
                    GRHS_[oGRHS+I+C_SPLPCM[13]*s1GRHS] = USOL_[oUSOL+I+C_SPLPCM[13]*s1USOL]
            IORD = IORDER
            PERTRB_[oPERTRB] = 0.0
            chksng(_MBDCND, _NBDCND, _ALPHA, _BETA, _GAMA, _XNU, _COFX, _COFY, (SINGLR_, 0))
            if SINGLR_[0]:
                trisp((C_SPLPCM, 8), _AM, _BM, _CM, _DM, _UM, _ZM)
            if SINGLR_[0]:
                trisp((C_SPLPCM, 9), _AN, _BN, _CN, _DN, _UN, _ZN)
            if INTL == 0:
                blktri(_INTL, ([NP], 0), (C_SPLPCM, 9), _AN, _BN, _CN, ([MP], 0), (C_SPLPCM, 8), _AM, _BM, _CM, _IDMN, (USOL_, oUSOL+C_SPLPCM[10]+C_SPLPCM[12]*s1USOL), _IERROR, _W)
            if IERROR_[oIERROR] != 0:
                return
            while True:
                if SINGLR_[0]:
                    orthog(_USOL, _IDMN, _ZN, _ZM, _PERTRB)
                blktri(([I1], 0), ([NP], 0), (C_SPLPCM, 9), _AN, _BN, _CN, ([MP], 0), (C_SPLPCM, 8), _AM, _BM, _CM, _IDMN, (USOL_, oUSOL+C_SPLPCM[10]+C_SPLPCM[12]*s1USOL), _IERROR, _W)
                if IERROR_[oIERROR] != 0:
                    return
                if C_SPLPCM[0] == 1:
                    for J in range(1, C_SPLPCM[3] + 1):
                        USOL_[oUSOL+C_SPLPCM[2]+J*s1USOL] = USOL_[oUSOL+J*s1USOL+1]
                if C_SPLPCM[1] == 1:
                    for I in range(1, C_SPLPCM[2] + 1):
                        USOL_[oUSOL+I+C_SPLPCM[3]*s1USOL] = USOL_[oUSOL+I+s1USOL]
                if SINGLR_[0]:
                    minsol(_USOL, _IDMN, _ZN, _ZM, ([PRTRB], 0))
                if IORD == 2:
                    return
                IORD = 2
                defer(_COFX, _COFY, _IDMN, _USOL, _GRHS)
                continue
        break
