from .._rt import sqrt
from .cgbsl import cgbsl
from .cgesl import cgesl
from .scnrm2 import scnrm2

def cdcor(_DFDY, _EL, _FA, _H, _IERROR, _IMPL, _IPVT, _MATDIM, _MITER, _ML, _MU, _N, _NDE, _NQ, _T, _USERS, _Y, _YH, _YWT, _EVALFA, _SAVE1, _SAVE2, _A, _D, _JSTATE):
    """Subroutine CDCOR computes corrections to the Y array."""
    H_, oH = _H
    IERROR = _IERROR[0][_IERROR[1]]
    IMPL_, oIMPL = _IMPL
    MATDIM_, oMATDIM = _MATDIM
    MITER = _MITER[0][_MITER[1]]
    ML_, oML = _ML
    MU_, oMU = _MU
    N_, oN = _N
    NDE_, oNDE = _NDE
    NQ = _NQ[0][_NQ[1]]
    T_, oT = _T
    EVALFA_, oEVALFA = _EVALFA
    D_, oD = _D
    JSTATE_, oJSTATE = _JSTATE
    IFLAG_ = [0]
    I = J = MW = 0
    DFDY_, oDFDY_ = _DFDY
    s1DFDY = MATDIM_[oMATDIM]
    oDFDY = oDFDY_ - s1DFDY - 1
    EL_, oEL_ = _EL
    oEL = oEL_ - 14
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    YH_, oYH_ = _YH
    s1YH = N_[oN]
    oYH = oYH_ - s1YH - 1
    YWT_, oYWT_ = _YWT
    oYWT = oYWT_ - 1
    SAVE1_, oSAVE1_ = _SAVE1
    oSAVE1 = oSAVE1_ - 1
    SAVE2_, oSAVE2_ = _SAVE2
    oSAVE2 = oSAVE2_ - 1
    A_, oA_ = _A
    s1A = MATDIM_[oMATDIM]
    oA = oA_ - s1A - 1
    if MITER == 0:
        if IERROR == 1 or IERROR == 5:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = (H_[oH]*SAVE2_[oSAVE2+I] - YH_[oYH+I+2*s1YH] - SAVE1_[oSAVE1+I])/YWT_[oYWT+I]
        else:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = (H_[oH]*SAVE2_[oSAVE2+I] - YH_[oYH+I+2*s1YH] - SAVE1_[oSAVE1+I])/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
        D_[oD] = scnrm2(_N, _SAVE1, ([1], 0))/sqrt(float(N_[oN]))
        for I in range(1, N_[oN] + 1):
            SAVE1_[oSAVE1+I] = H_[oH]*SAVE2_[oSAVE2+I] - YH_[oYH+I+2*s1YH]
    elif MITER == 1 or MITER == 2:
        if IMPL_[oIMPL] == 0:
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I] - YH_[oYH+I+2*s1YH] - SAVE1_[oSAVE1+I]
        elif IMPL_[oIMPL] == 1:
            if EVALFA_[oEVALFA]:
                _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 9
                    return
            else:
                EVALFA_[oEVALFA] = True
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I]
            for J in range(1, N_[oN] + 1):
                for I in range(1, N_[oN] + 1):
                    SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I] - A_[oA+I+J*s1A]*(YH_[oYH+J+2*s1YH] + SAVE1_[oSAVE1+J])
        elif IMPL_[oIMPL] == 2:
            if EVALFA_[oEVALFA]:
                _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 9
                    return
            else:
                EVALFA_[oEVALFA] = True
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I] - A_[oA+I+s1A]*(YH_[oYH+I+2*s1YH] + SAVE1_[oSAVE1+I])
        elif IMPL_[oIMPL] == 3:
            if EVALFA_[oEVALFA]:
                _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 9
                    return
            else:
                EVALFA_[oEVALFA] = True
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I]
            for J in range(1, NDE_[oNDE] + 1):
                for I in range(1, NDE_[oNDE] + 1):
                    SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I] - A_[oA+I+J*s1A]*(YH_[oYH+J+2*s1YH] + SAVE1_[oSAVE1+J])
        cgesl(_DFDY, _MATDIM, _N, _IPVT, _SAVE2, ([0], 0))
        if IERROR == 1 or IERROR == 5:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = SAVE1_[oSAVE1+I] + SAVE2_[oSAVE2+I]
                SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I]/YWT_[oYWT+I]
        else:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = SAVE1_[oSAVE1+I] + SAVE2_[oSAVE2+I]
                SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I]/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
        D_[oD] = scnrm2(_N, _SAVE2, ([1], 0))/sqrt(float(N_[oN]))
    elif MITER == 4 or MITER == 5:
        if IMPL_[oIMPL] == 0:
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I] - YH_[oYH+I+2*s1YH] - SAVE1_[oSAVE1+I]
        elif IMPL_[oIMPL] == 1:
            if EVALFA_[oEVALFA]:
                _FA(_N, _T, _Y, (A_, oA+ML_[oML]+s1A+1), _MATDIM, _ML, _MU, _NDE)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 9
                    return
            else:
                EVALFA_[oEVALFA] = True
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I]
            MW = ML_[oML] + 1 + MU_[oMU]
            for J in range(1, N_[oN] + 1):
                for I in range(max(ML_[oML] + 1, MW + 1 - J), min(MW + N_[oN] - J, MW + ML_[oML]) + 1):
                    SAVE2_[oSAVE2+I + J - MW] = SAVE2_[oSAVE2+I + J - MW] - A_[oA+I+J*s1A]*(YH_[oYH+J+2*s1YH] + SAVE1_[oSAVE1+J])
        elif IMPL_[oIMPL] == 2:
            if EVALFA_[oEVALFA]:
                _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 9
                    return
            else:
                EVALFA_[oEVALFA] = True
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I] - A_[oA+I+s1A]*(YH_[oYH+I+2*s1YH] + SAVE1_[oSAVE1+I])
        elif IMPL_[oIMPL] == 3:
            if EVALFA_[oEVALFA]:
                _FA(_N, _T, _Y, (A_, oA+ML_[oML]+s1A+1), _MATDIM, _ML, _MU, _NDE)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 9
                    return
            else:
                EVALFA_[oEVALFA] = True
            for I in range(1, N_[oN] + 1):
                SAVE2_[oSAVE2+I] = H_[oH]*SAVE2_[oSAVE2+I]
            MW = ML_[oML] + 1 + MU_[oMU]
            for J in range(1, NDE_[oNDE] + 1):
                for I in range(max(ML_[oML] + 1, MW + 1 - J), min(MW + NDE_[oNDE] - J, MW + ML_[oML]) + 1):
                    SAVE2_[oSAVE2+I + J - MW] = SAVE2_[oSAVE2+I + J - MW] - A_[oA+I+J*s1A]*(YH_[oYH+J+2*s1YH] + SAVE1_[oSAVE1+J])
        cgbsl(_DFDY, _MATDIM, _N, _ML, _MU, _IPVT, _SAVE2, ([0], 0))
        if IERROR == 1 or IERROR == 5:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = SAVE1_[oSAVE1+I] + SAVE2_[oSAVE2+I]
                SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I]/YWT_[oYWT+I]
        else:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = SAVE1_[oSAVE1+I] + SAVE2_[oSAVE2+I]
                SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I]/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
        D_[oD] = scnrm2(_N, _SAVE2, ([1], 0))/sqrt(float(N_[oN]))
    elif MITER == 3:
        IFLAG_[0] = 2
        _USERS(_Y, (YH_, oYH+2*s1YH+1), _YWT, _SAVE1, _SAVE2, _T, _H, (EL_, oEL+NQ*13+1), _IMPL, _N, _NDE, (IFLAG_, 0))
        if N_[oN] == 0:
            JSTATE_[oJSTATE] = 10
            return
        if IERROR == 1 or IERROR == 5:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = SAVE1_[oSAVE1+I] + SAVE2_[oSAVE2+I]
                SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I]/YWT_[oYWT+I]
        else:
            for I in range(1, N_[oN] + 1):
                SAVE1_[oSAVE1+I] = SAVE1_[oSAVE1+I] + SAVE2_[oSAVE2+I]
                SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I]/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
        D_[oD] = scnrm2(_N, _SAVE2, ([1], 0))/sqrt(float(N_[oN]))
    return
