from .._rt import sqrt
from .d1mach import d1mach
from .dcopy import dcopy
from .dnrm2 import dnrm2
from .dpigmr import dpigmr

def dgmres(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _SB, _SX, _RGWK, _LRGW, _IGWK, _LIGW, _RWORK, _IWORK):
    """Preconditioned GMRES iterative sparse Ax=b solver. This routine uses the generalized minimum residual (GMRES) method with preconditioning to solve non-symmetric linear systems of the form: Ax = b."""
    N_, oN = _N
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    ITOL = _ITOL[0][_ITOL[1]]
    TOL_, oTOL = _TOL
    ITMAX = _ITMAX[0][_ITMAX[1]]
    ITER_, oITER = _ITER
    ERR_, oERR = _ERR
    IERR_, oIERR = _IERR
    IUNIT = _IUNIT[0][_IUNIT[1]]
    LRGW = _LRGW[0][_LRGW[1]]
    LIGW = _LIGW[0][_LIGW[1]]
    RHOL_ = [0.0]
    IFLAG_ = [0]
    LGMR_ = [0]
    NMSL_ = [0]
    BNRM = SUM = 0.0
    I = JPRE = JSCAL = KMP = LDL = LHES = LQ = LR = LV = LW = LXL = LZ = 0
    LZM1 = MAXL = MAXLP1 = NMS = NRMAX = NRSTS = 0
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    SB_, oSB_ = _SB
    oSB = oSB_ - 1
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    RGWK_, oRGWK_ = _RGWK
    oRGWK = oRGWK_ - 1
    IGWK_, oIGWK_ = _IGWK
    oIGWK = oIGWK_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            MAXL = IGWK_[oIGWK+1]
            if MAXL == 0:
                MAXL = 10
            if MAXL > N_[oN]:
                MAXL = N_[oN]
            KMP = IGWK_[oIGWK+2]
            if KMP == 0:
                KMP = MAXL
            if KMP > MAXL:
                KMP = MAXL
            JSCAL = IGWK_[oIGWK+3]
            JPRE = IGWK_[oIGWK+4]
            if not (ITOL < 0 or ITOL > 3 and ITOL != 11):
                if ITOL == 1 and JPRE < 0:
                    _p1 = 650
                    continue
                if ITOL == 2 and JPRE >= 0:
                    _p1 = 650
                    continue
                NRMAX = IGWK_[oIGWK+5]
                if NRMAX == 0:
                    NRMAX = 10
                if NRMAX == -1:
                    NRMAX = 0
                if TOL_[oTOL] == 0.0:
                    TOL_[oTOL] = 500*d1mach(([3], 0))
                ITER_[oITER] = 0
                NMS = 0
                NRSTS = 0
                MAXLP1 = MAXL + 1
                LV = 1
                LR = LV + N_[oN]*MAXLP1
                LHES = LR + N_[oN] + 1
                LQ = LHES + MAXL*MAXLP1
                LDL = LQ + 2*MAXL
                LW = LDL + N_[oN]
                LXL = LW + N_[oN]
                LZ = LXL + N_[oN]
                IGWK_[oIGWK+6] = LZ + N_[oN] - 1
                if LZ + N_[oN] - 1 > LRGW:
                    ERR_[oERR] = TOL_[oTOL]
                    IERR_[oIERR] = -1
                    return
                if JPRE < 0:
                    _MSOLVE(_N, _B, (RGWK_, oRGWK+LR), _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
                    NMS = NMS + 1
                else:
                    dcopy(_N, _B, ([1], 0), (RGWK_, oRGWK+LR), ([1], 0))
                if JSCAL == 2 or JSCAL == 3:
                    SUM = 0.0
                    for I in range(1, N_[oN] + 1):
                        SUM = SUM + (RGWK_[oRGWK+LR - 1 + I]*SB_[oSB+I])**2
                    BNRM = sqrt(SUM)
                else:
                    BNRM = dnrm2(_N, (RGWK_, oRGWK+LR), ([1], 0))
                _MATVEC(_N, _X, (RGWK_, oRGWK+LR), _NELT, _IA, _JA, _A, _ISYM)
                for I in range(1, N_[oN] + 1):
                    RGWK_[oRGWK+LR - 1 + I] = B_[oB+I] - RGWK_[oRGWK+LR - 1 + I]
                while True:
                    if NRSTS > NRMAX:
                        IGWK_[oIGWK+7] = NMS
                        RGWK_[oRGWK+1] = RHOL_[0]
                        IERR_[oIERR] = 1
                        return
                    if NRSTS > 0:
                        dcopy(_N, (RGWK_, oRGWK+LDL), ([1], 0), (RGWK_, oRGWK+LR), ([1], 0))
                    dpigmr(_N, (RGWK_, oRGWK+LR), _SB, _SX, ([JSCAL], 0), ([MAXL], 0), ([MAXLP1], 0), ([KMP], 0), ([NRSTS], 0), ([JPRE], 0), _MATVEC, _MSOLVE, (NMSL_, 0), (RGWK_, oRGWK+LZ), (RGWK_, oRGWK+LV), (RGWK_, oRGWK+LHES), (RGWK_, oRGWK+LQ), (LGMR_, 0), _RWORK, _IWORK, (RGWK_, oRGWK+LW), (RGWK_, oRGWK+LDL), (RHOL_, 0), ([NRMAX], 0), _B, ([BNRM], 0), _X, (RGWK_, oRGWK+LXL), _ITOL, _TOL, _NELT, _IA, _JA, _A, _ISYM, _IUNIT, (IFLAG_, 0), _ERR)
                    ITER_[oITER] = ITER_[oITER] + LGMR_[0]
                    NMS = NMS + NMSL_[0]
                    LZM1 = LZ - 1
                    for I in range(1, N_[oN] + 1):
                        X_[oX+I] = X_[oX+I] + RGWK_[oRGWK+LZM1 + I]
                    if IFLAG_[0] != 0:
                        if IFLAG_[0] == 1:
                            NRSTS = NRSTS + 1
                            continue
                        if IFLAG_[0] == 2:
                            IGWK_[oIGWK+7] = NMS
                            RGWK_[oRGWK+1] = RHOL_[0]
                            IERR_[oIERR] = 2
                            return
                    break
                IGWK_[oIGWK+7] = NMS
                RGWK_[oRGWK+1] = RHOL_[0]
                IERR_[oIERR] = 0
                return
            _p1 = 650
        if _p1 == 650:
            ERR_[oERR] = TOL_[oTOL]
            IERR_[oIERR] = -2
            return
        break
