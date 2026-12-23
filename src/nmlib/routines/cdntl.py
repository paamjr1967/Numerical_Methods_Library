from .._rt import _sign, sqrt
from .cdcst import cdcst
from .cdscl import cdscl
from .cgbfa import cgbfa
from .cgbsl import cgbsl
from .cgefa import cgefa
from .cgesl import cgesl
from .scnrm2 import scnrm2

def cdntl(_EPS, _F, _FA, _HMAX, _HOLD, _IMPL, _JTASK, _MATDIM, _MAXORD, _MINT, _MITER, _ML, _MU, _N, _NDE, _SAVE1, _T, _UROUND, _USERS, _Y, _YWT, _H, _MNTOLD, _MTROLD, _NFE, _RC, _YH, _A, _CONVRG, _EL, _FAC, _IER, _IPVT, _NQ, _NWAIT, _RH, _RMAX, _SAVE2, _TQ, _TREND, _ISWFLG, _JSTATE):
    """Subroutine CDNTL is called to set parameters on the first call to CDSTP, on an internal restart, or when the user has altered MINT, MITER, and/or H."""
    EPS = _EPS[0][_EPS[1]]
    HMAX = _HMAX[0][_HMAX[1]]
    HOLD_, oHOLD = _HOLD
    IMPL_, oIMPL = _IMPL
    JTASK = _JTASK[0][_JTASK[1]]
    MATDIM_, oMATDIM = _MATDIM
    MAXORD = _MAXORD[0][_MAXORD[1]]
    MINT = _MINT[0][_MINT[1]]
    MITER = _MITER[0][_MITER[1]]
    ML_, oML = _ML
    MU_, oMU = _MU
    N_, oN = _N
    NDE_, oNDE = _NDE
    T_, oT = _T
    UROUND = _UROUND[0][_UROUND[1]]
    H_, oH = _H
    MNTOLD_, oMNTOLD = _MNTOLD
    MTROLD_, oMTROLD = _MTROLD
    NFE_, oNFE = _NFE
    RC_, oRC = _RC
    CONVRG_, oCONVRG = _CONVRG
    IER_, oIER = _IER
    NQ_, oNQ = _NQ
    NWAIT_, oNWAIT = _NWAIT
    RH_, oRH = _RH
    RMAX_, oRMAX = _RMAX
    TREND_, oTREND = _TREND
    ISWFLG = _ISWFLG[0][_ISWFLG[1]]
    JSTATE_, oJSTATE = _JSTATE
    IFLAG_ = [0]
    INFO_ = [0]
    I = 0
    OLDL0 = SUM = 0.0
    SAVE1_, oSAVE1_ = _SAVE1
    oSAVE1 = oSAVE1_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    YWT_, oYWT_ = _YWT
    oYWT = oYWT_ - 1
    YH_, oYH_ = _YH
    s1YH = N_[oN]
    oYH = oYH_ - s1YH - 1
    A_, oA_ = _A
    s1A = MATDIM_[oMATDIM]
    oA = oA_ - s1A - 1
    EL_, oEL_ = _EL
    oEL = oEL_ - 14
    FAC_, oFAC_ = _FAC
    oFAC = oFAC_ - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    SAVE2_, oSAVE2_ = _SAVE2
    oSAVE2 = oSAVE2_ - 1
    TQ_, oTQ_ = _TQ
    oTQ = oTQ_ - 4
    IER_[oIER] = False
    if JTASK >= 0:
        if JTASK == 0:
            cdcst(_MAXORD, _MINT, _ISWFLG, _EL, _TQ)
            RMAX_[oRMAX] = 10000.0
        RC_[oRC] = 0.0
        CONVRG_[oCONVRG] = False
        TREND_[oTREND] = 1.0
        NQ_[oNQ] = 1
        NWAIT_[oNWAIT] = 3
        _F(_N, _T, _Y, _SAVE2)
        if N_[oN] == 0:
            JSTATE_[oJSTATE] = 6
            return
        NFE_[oNFE] = NFE_[oNFE] + 1
        if IMPL_[oIMPL] != 0:
            if MITER == 3:
                IFLAG_[0] = 0
                _USERS(_Y, _YH, _YWT, _SAVE1, _SAVE2, _T, _H, _EL, _IMPL, _N, _NDE, (IFLAG_, 0))
                if IFLAG_[0] == -1:
                    IER_[oIER] = True
                    return
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 10
                    return
            elif IMPL_[oIMPL] == 1:
                if MITER == 1 or MITER == 2:
                    _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
                    if N_[oN] == 0:
                        JSTATE_[oJSTATE] = 9
                        return
                    cgefa(_A, _MATDIM, _N, _IPVT, (INFO_, 0))
                    if INFO_[0] != 0:
                        IER_[oIER] = True
                        return
                    cgesl(_A, _MATDIM, _N, _IPVT, _SAVE2, ([0], 0))
                elif MITER == 4 or MITER == 5:
                    _FA(_N, _T, _Y, (A_, oA+ML_[oML]+s1A+1), _MATDIM, _ML, _MU, _NDE)
                    if N_[oN] == 0:
                        JSTATE_[oJSTATE] = 9
                        return
                    cgbfa(_A, _MATDIM, _N, _ML, _MU, _IPVT, (INFO_, 0))
                    if INFO_[0] != 0:
                        IER_[oIER] = True
                        return
                    cgbsl(_A, _MATDIM, _N, _ML, _MU, _IPVT, _SAVE2, ([0], 0))
            elif IMPL_[oIMPL] == 2:
                _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
                if N_[oN] == 0:
                    JSTATE_[oJSTATE] = 9
                    return
                for I in range(1, NDE_[oNDE] + 1):
                    if A_[oA+I+s1A] == 0.0:
                        IER_[oIER] = True
                        return
                    else:
                        SAVE2_[oSAVE2+I] = SAVE2_[oSAVE2+I]/A_[oA+I+s1A]
                for I in range(NDE_[oNDE] + 1, N_[oN] + 1):
                    A_[oA+I+s1A] = complex(0.0)
            elif IMPL_[oIMPL] == 3:
                if MITER == 1 or MITER == 2:
                    _FA(_N, _T, _Y, _A, _MATDIM, _ML, _MU, _NDE)
                    if N_[oN] == 0:
                        JSTATE_[oJSTATE] = 9
                        return
                    cgefa(_A, _MATDIM, _NDE, _IPVT, (INFO_, 0))
                    if INFO_[0] != 0:
                        IER_[oIER] = True
                        return
                    cgesl(_A, _MATDIM, _NDE, _IPVT, _SAVE2, ([0], 0))
                elif MITER == 4 or MITER == 5:
                    _FA(_N, _T, _Y, (A_, oA+ML_[oML]+s1A+1), _MATDIM, _ML, _MU, _NDE)
                    if N_[oN] == 0:
                        JSTATE_[oJSTATE] = 9
                        return
                    cgbfa(_A, _MATDIM, _NDE, _ML, _MU, _IPVT, (INFO_, 0))
                    if INFO_[0] != 0:
                        IER_[oIER] = True
                        return
                    cgbsl(_A, _MATDIM, _NDE, _ML, _MU, _IPVT, _SAVE2, ([0], 0))
        for I in range(1, NDE_[oNDE] + 1):
            SAVE1_[oSAVE1+I] = SAVE2_[oSAVE2+I]/max(1.0, abs(YWT_[oYWT+I]))
        SUM = scnrm2(_NDE, _SAVE1, ([1], 0))/sqrt(float(NDE_[oNDE]))
        if SUM > EPS/abs(H_[oH]):
            H_[oH] = _sign(EPS/SUM, H_[oH])
        for I in range(1, N_[oN] + 1):
            YH_[oYH+I+2*s1YH] = H_[oH]*SAVE2_[oSAVE2+I]
        if MITER == 2 or MITER == 5 or ISWFLG == 3:
            for I in range(1, N_[oN] + 1):
                FAC_[oFAC+I] = complex(sqrt(UROUND))
    else:
        if MITER != MTROLD_[oMTROLD]:
            MTROLD_[oMTROLD] = MITER
            RC_[oRC] = 0.0
            CONVRG_[oCONVRG] = False
        if MINT != MNTOLD_[oMNTOLD]:
            MNTOLD_[oMNTOLD] = MINT
            OLDL0 = EL_[oEL+NQ_[oNQ]*13+1]
            cdcst(_MAXORD, _MINT, _ISWFLG, _EL, _TQ)
            RC_[oRC] = RC_[oRC]*EL_[oEL+NQ_[oNQ]*13+1]/OLDL0
            NWAIT_[oNWAIT] = NQ_[oNQ] + 2
        if H_[oH] != HOLD_[oHOLD]:
            NWAIT_[oNWAIT] = NQ_[oNQ] + 2
            RH_[oRH] = H_[oH]/HOLD_[oHOLD]
            cdscl(_HMAX, _N, _NQ, _RMAX, _HOLD, _RC, _RH, _YH)
    return
