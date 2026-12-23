from .._rt import _drange, _pow, _sign, sqrt
from .sgbfa import sgbfa
from .sgefa import sgefa
from .snrm2 import snrm2

def sdpst(_EL, _F, _FA, _H, _IMPL, _JACOBN, _MATDIM, _MITER, _ML, _MU, _N, _NDE, _NQ, _SAVE2, _T, _USERS, _Y, _YH, _YWT, _UROUND, _NFE, _NJE, _A, _DFDY, _FAC, _IER, _IPVT, _SAVE1, _ISWFLG, _BND, _JSTATE):
    """Subroutine SDPST evaluates the Jacobian matrix of the right hand side of the differential equations."""
    H_, oH = _H
    IMPL_, oIMPL = _IMPL
    MATDIM_, oMATDIM = _MATDIM
    MITER = _MITER[0][_MITER[1]]
    ML_, oML = _ML
    MU_, oMU = _MU
    N_, oN = _N
    NDE_, oNDE = _NDE
    NQ = _NQ[0][_NQ[1]]
    T_, oT = _T
    UROUND = _UROUND[0][_UROUND[1]]
    NFE_, oNFE = _NFE
    NJE_, oNJE = _NJE
    IER_, oIER = _IER
    ISWFLG = _ISWFLG[0][_ISWFLG[1]]
    BND_, oBND = _BND
    JSTATE_, oJSTATE = _JSTATE
    IFLAG_ = [0]
    INFO_ = [0]
    I = IMAX = J = J2 = K = MW = 0
    BL = BP = BR = DFDYMX = DIFF = DY = FACMIN = FACTOR = SCALE = YJ = YS = 0.0
    EL_, oEL_ = _EL
    oEL = oEL_ - 14
    SAVE2_, oSAVE2_ = _SAVE2
    oSAVE2 = oSAVE2_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    YH_, oYH_ = _YH
    s1YH = N_[oN]
    oYH = oYH_ - s1YH - 1
    YWT_, oYWT_ = _YWT
    oYWT = oYWT_ - 1
    A_, oA_ = _A
    s1A = MATDIM_[oMATDIM]
    oA = oA_ - s1A - 1
    DFDY_, oDFDY_ = _DFDY
    s1DFDY = MATDIM_[oMATDIM]
    oDFDY = oDFDY_ - s1DFDY - 1
    FAC_, oFAC_ = _FAC
    oFAC = oFAC_ - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    SAVE1_, oSAVE1_ = _SAVE1
    oSAVE1 = oSAVE1_ - 1
    NJE_[oNJE] = NJE_[oNJE] + 1
    IER_[oIER] = False
    if MITER == 1 or MITER == 2:
        if MITER == 1:
            _JACOBN(_N, _T, _Y, _DFDY, _MATDIM, _ML, _MU)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 8
                return
            if ISWFLG == 3:
                BND_[oBND] = snrm2(([N_[oN]*N_[oN]], 0), _DFDY, ([1], 0))
            FACTOR = -(EL_[oEL+NQ*13+1]*H_[oH])
            for J in range(1, N_[oN] + 1):
                for I in range(1, N_[oN] + 1):
                    DFDY_[oDFDY+I+J*s1DFDY] = FACTOR*DFDY_[oDFDY+I+J*s1DFDY]
        elif MITER == 2:
            BR = _pow(UROUND, 0.875)
            BL = _pow(UROUND, 0.75)
            BP = _pow(UROUND, -0.15)
            FACMIN = _pow(UROUND, 0.78)
            for J in range(1, N_[oN] + 1):
                YS = max(abs(YWT_[oYWT+J]), abs(Y_[oY+J]))
                while True:
                    DY = FAC_[oFAC+J]*YS
                    if DY == 0.0:
                        if FAC_[oFAC+J] < 0.5:
                            FAC_[oFAC+J] = min(100.0*FAC_[oFAC+J], 0.5)
                            continue
                        else:
                            DY = YS
                    break
                if NQ == 1:
                    DY = _sign(DY, SAVE2_[oSAVE2+J])
                else:
                    DY = _sign(DY, YH_[oYH+J+3*s1YH])
                DY = Y_[oY+J] + DY - Y_[oY+J]
                YJ = Y_[oY+J]
                Y_[oY+J] = Y_[oY+J] + DY
                _F(_N, _T, _Y, _SAVE1)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 6
                    return
                Y_[oY+J] = YJ
                FACTOR = -(EL_[oEL+NQ*13+1]*H_[oH]/DY)
                for I in range(1, N_[oN] + 1):
                    DFDY_[oDFDY+I+J*s1DFDY] = (SAVE1_[oSAVE1+I] - SAVE2_[oSAVE2+I])*FACTOR
                DIFF = abs(SAVE2_[oSAVE2+1] - SAVE1_[oSAVE1+1])
                IMAX = 1
                for I in range(2, N_[oN] + 1):
                    if abs(SAVE2_[oSAVE2+I] - SAVE1_[oSAVE1+I]) > DIFF:
                        IMAX = I
                        DIFF = abs(SAVE2_[oSAVE2+I] - SAVE1_[oSAVE1+I])
                if min(abs(SAVE2_[oSAVE2+IMAX]), abs(SAVE1_[oSAVE1+IMAX])) > 0.0:
                    SCALE = max(abs(SAVE2_[oSAVE2+IMAX]), abs(SAVE1_[oSAVE1+IMAX]))
                    if DIFF > 0.5*SCALE:
                        FAC_[oFAC+J] = max(FACMIN, FAC_[oFAC+J]*0.5)
                    elif BR*SCALE <= DIFF and DIFF <= BL*SCALE:
                        FAC_[oFAC+J] = min(FAC_[oFAC+J]*2.0, 0.5)
                    elif DIFF < BR*SCALE:
                        FAC_[oFAC+J] = min(BP*FAC_[oFAC+J], 0.5)
            if ISWFLG == 3:
                BND_[oBND] = snrm2(([N_[oN]*N_[oN]], 0), _DFDY, ([1], 0))/(-(EL_[oEL+NQ*13+1]*H_[oH]))
            NFE_[oNFE] = NFE_[oNFE] + N_[oN]
        if IMPL_[oIMPL] == 0:
            for I in range(1, N_[oN] + 1):
                DFDY_[oDFDY+I+I*s1DFDY] = DFDY_[oDFDY+I+I*s1DFDY] + 1.0
        elif IMPL_[oIMPL] == 1:
            _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 9
                return
            for J in range(1, N_[oN] + 1):
                for I in range(1, N_[oN] + 1):
                    DFDY_[oDFDY+I+J*s1DFDY] = DFDY_[oDFDY+I+J*s1DFDY] + A_[oA+I+J*s1A]
        elif IMPL_[oIMPL] == 2:
            _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 9
                return
            for I in range(1, NDE_[oNDE] + 1):
                DFDY_[oDFDY+I+I*s1DFDY] = DFDY_[oDFDY+I+I*s1DFDY] + A_[oA+I+s1A]
        elif IMPL_[oIMPL] == 3:
            _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 9
                return
            for J in range(1, NDE_[oNDE] + 1):
                for I in range(1, NDE_[oNDE] + 1):
                    DFDY_[oDFDY+I+J*s1DFDY] = DFDY_[oDFDY+I+J*s1DFDY] + A_[oA+I+J*s1A]
        sgefa(_DFDY, _MATDIM, _N, _IPVT, (INFO_, 0))
        if INFO_[0] != 0:
            IER_[oIER] = True
    elif MITER == 4 or MITER == 5:
        if MITER == 4:
            _JACOBN(_N, _T, _Y, (DFDY_, oDFDY+ML_[oML]+s1DFDY+1), _MATDIM, _ML, _MU)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 8
                return
            FACTOR = -(EL_[oEL+NQ*13+1]*H_[oH])
            MW = ML_[oML] + MU_[oMU] + 1
            for J in range(1, N_[oN] + 1):
                for I in range(max(ML_[oML] + 1, MW + 1 - J), min(MW + N_[oN] - J, MW + ML_[oML]) + 1):
                    DFDY_[oDFDY+I+J*s1DFDY] = FACTOR*DFDY_[oDFDY+I+J*s1DFDY]
        elif MITER == 5:
            BR = _pow(UROUND, 0.875)
            BL = _pow(UROUND, 0.75)
            BP = _pow(UROUND, -0.15)
            FACMIN = _pow(UROUND, 0.78)
            MW = ML_[oML] + MU_[oMU] + 1
            J2 = min(MW, N_[oN])
            for J in range(1, J2 + 1):
                for K in _drange(J, N_[oN], MW):
                    YS = max(abs(YWT_[oYWT+K]), abs(Y_[oY+K]))
                    while True:
                        DY = FAC_[oFAC+K]*YS
                        if DY == 0.0:
                            if FAC_[oFAC+K] < 0.5:
                                FAC_[oFAC+K] = min(100.0*FAC_[oFAC+K], 0.5)
                                continue
                            else:
                                DY = YS
                        break
                    if NQ == 1:
                        DY = _sign(DY, SAVE2_[oSAVE2+K])
                    else:
                        DY = _sign(DY, YH_[oYH+K+3*s1YH])
                    DY = Y_[oY+K] + DY - Y_[oY+K]
                    DFDY_[oDFDY+MW+K*s1DFDY] = Y_[oY+K]
                    Y_[oY+K] = Y_[oY+K] + DY
                _F(_N, _T, _Y, _SAVE1)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 6
                    return
                for K in _drange(J, N_[oN], MW):
                    Y_[oY+K] = DFDY_[oDFDY+MW+K*s1DFDY]
                    YS = max(abs(YWT_[oYWT+K]), abs(Y_[oY+K]))
                    DY = FAC_[oFAC+K]*YS
                    if DY == 0.0:
                        DY = YS
                    if NQ == 1:
                        DY = _sign(DY, SAVE2_[oSAVE2+K])
                    else:
                        DY = _sign(DY, YH_[oYH+K+3*s1YH])
                    DY = Y_[oY+K] + DY - Y_[oY+K]
                    FACTOR = -(EL_[oEL+NQ*13+1]*H_[oH]/DY)
                    for I in range(max(ML_[oML] + 1, MW + 1 - K), min(MW + N_[oN] - K, MW + ML_[oML]) + 1):
                        DFDY_[oDFDY+I+K*s1DFDY] = FACTOR*(SAVE1_[oSAVE1+I + K - MW] - SAVE2_[oSAVE2+I + K - MW])
                    IMAX = max(1, K - MU_[oMU])
                    DIFF = abs(SAVE2_[oSAVE2+IMAX] - SAVE1_[oSAVE1+IMAX])
                    for I in range(max(1, K - MU_[oMU]) + 1, min(K + ML_[oML], N_[oN]) + 1):
                        if abs(SAVE2_[oSAVE2+I] - SAVE1_[oSAVE1+I]) > DIFF:
                            IMAX = I
                            DIFF = abs(SAVE2_[oSAVE2+I] - SAVE1_[oSAVE1+I])
                    if min(abs(SAVE2_[oSAVE2+IMAX]), abs(SAVE1_[oSAVE1+IMAX])) > 0.0:
                        SCALE = max(abs(SAVE2_[oSAVE2+IMAX]), abs(SAVE1_[oSAVE1+IMAX]))
                        if DIFF > 0.5*SCALE:
                            FAC_[oFAC+J] = max(FACMIN, FAC_[oFAC+J]*0.5)
                        elif BR*SCALE <= DIFF and DIFF <= BL*SCALE:
                            FAC_[oFAC+J] = min(FAC_[oFAC+J]*2.0, 0.5)
                        elif DIFF < BR*SCALE:
                            FAC_[oFAC+K] = min(BP*FAC_[oFAC+K], 0.5)
            NFE_[oNFE] = NFE_[oNFE] + J2
        if ISWFLG == 3:
            DFDYMX = 0.0
            for J in range(1, N_[oN] + 1):
                for I in range(max(ML_[oML] + 1, MW + 1 - J), min(MW + N_[oN] - J, MW + ML_[oML]) + 1):
                    DFDYMX = max(DFDYMX, abs(DFDY_[oDFDY+I+J*s1DFDY]))
            BND_[oBND] = 0.0
            if DFDYMX != 0.0:
                for J in range(1, N_[oN] + 1):
                    for I in range(max(ML_[oML] + 1, MW + 1 - J), min(MW + N_[oN] - J, MW + ML_[oML]) + 1):
                        BND_[oBND] = BND_[oBND] + (DFDY_[oDFDY+I+J*s1DFDY]/DFDYMX)**2
                BND_[oBND] = DFDYMX*sqrt(BND_[oBND])/(-(EL_[oEL+NQ*13+1]*H_[oH]))
        if IMPL_[oIMPL] == 0:
            for J in range(1, N_[oN] + 1):
                DFDY_[oDFDY+MW+J*s1DFDY] = DFDY_[oDFDY+MW+J*s1DFDY] + 1.0
        elif IMPL_[oIMPL] == 1:
            _FA(_N, _T, _Y, (A_, oA+ML_[oML]+s1A+1), _MATDIM, _ML, _MU, _NDE)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 9
                return
            for J in range(1, N_[oN] + 1):
                for I in range(max(ML_[oML] + 1, MW + 1 - J), min(MW + N_[oN] - J, MW + ML_[oML]) + 1):
                    DFDY_[oDFDY+I+J*s1DFDY] = DFDY_[oDFDY+I+J*s1DFDY] + A_[oA+I+J*s1A]
        elif IMPL_[oIMPL] == 2:
            _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 9
                return
            for J in range(1, NDE_[oNDE] + 1):
                DFDY_[oDFDY+MW+J*s1DFDY] = DFDY_[oDFDY+MW+J*s1DFDY] + A_[oA+J+s1A]
        elif IMPL_[oIMPL] == 3:
            _FA(_N, _T, _Y, (A_, oA+ML_[oML]+s1A+1), _MATDIM, _ML, _MU, _NDE)
            if N_[oN] == 0:
                JSTATE_[oJSTATE] = 9
                return
            for J in range(1, NDE_[oNDE] + 1):
                for I in range(max(ML_[oML] + 1, MW + 1 - J), min(MW + NDE_[oNDE] - J, MW + ML_[oML]) + 1):
                    DFDY_[oDFDY+I+J*s1DFDY] = DFDY_[oDFDY+I+J*s1DFDY] + A_[oA+I+J*s1A]
        sgbfa(_DFDY, _MATDIM, _N, _ML, _MU, _IPVT, (INFO_, 0))
        if INFO_[0] != 0:
            IER_[oIER] = True
    elif MITER == 3:
        IFLAG_[0] = 1
        _USERS(_Y, (YH_, oYH+2*s1YH+1), _YWT, _SAVE1, _SAVE2, _T, _H, (EL_, oEL+NQ*13+1), _IMPL, _N, _NDE, (IFLAG_, 0))
        if IFLAG_[0] == -1:
            IER_[oIER] = True
            return
        if N_[oN] == 0:
            JSTATE_[oJSTATE] = 10
            return
    return
