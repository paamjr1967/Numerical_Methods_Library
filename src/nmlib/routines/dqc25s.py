from .._rt import _pow, log
from .dqcheb import dqcheb
from .dqk15w import dqk15w
from .dqwgts import dqwgts

X = [0.9914448613738104, 0.9659258262890683, 0.9238795325112868, 0.8660254037844386, 0.7933533402912352, 
    0.7071067811865475, 0.6087614290087205, 0.5, 0.3826834323650898, 0.2588190451025208, 0.1305261922200516]

def dqc25s(_F, _A, _B, _BL, _BR, _ALFA, _BETA, _RI, _RJ, _RG, _RH, _RESULT, _ABSERR, _RESASC, _INTEGR, _NEV):
    """To compute I = Integral of F*W over (BL,BR), with error estimate, where the weight function W has a singular behaviour of ALGEBRAICO-LOGARITHMIC type at the points A and/or B. (BL,BR) is a part of (A,B)."""
    A_, oA = _A
    B_, oB = _B
    BL = _BL[0][_BL[1]]
    BR = _BR[0][_BR[1]]
    ALFA_, oALFA = _ALFA
    BETA_, oBETA = _BETA
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    RESASC_, oRESASC = _RESASC
    INTEGR_, oINTEGR = _INTEGR
    NEV_, oNEV = _NEV
    CENTR_ = [0.0]
    RESABS_ = [0.0]
    DC = FACTOR = FIX = HLGTH = RES12 = RES24 = U = 0.0
    I = ISYM = 0
    RI_, oRI_ = _RI
    oRI = oRI_ - 1
    RJ_, oRJ_ = _RJ
    oRJ = oRJ_ - 1
    RG_, oRG_ = _RG
    oRG = oRG_ - 1
    RH_, oRH_ = _RH
    oRH = oRH_ - 1
    CHEB12 = [0.0]*13
    CHEB24 = [0.0]*25
    FVAL = [0.0]*25
    NEV_[oNEV] = 25
    if BL == A_[oA] and (ALFA_[oALFA] != 0.0 or INTEGR_[oINTEGR] == 2 or INTEGR_[oINTEGR] == 4):
        HLGTH = 0.5*(BR - BL)
        CENTR_[0] = 0.5*(BR + BL)
        FIX = B_[oB] - CENTR_[0]
        FVAL[0] = 0.5*_F(([HLGTH + CENTR_[0]], 0))*_pow(FIX - HLGTH, BETA_[oBETA])
        FVAL[12] = _F((CENTR_, 0))*_pow(FIX, BETA_[oBETA])
        FVAL[24] = 0.5*_F(([CENTR_[0] - HLGTH], 0))*_pow(FIX + HLGTH, BETA_[oBETA])
        for I in range(2, 13):
            U = HLGTH*X[I-2]
            ISYM = 26 - I
            FVAL[I-1] = _F(([U + CENTR_[0]], 0))*_pow(FIX - U, BETA_[oBETA])
            FVAL[ISYM-1] = _F(([CENTR_[0] - U], 0))*_pow(FIX + U, BETA_[oBETA])
        FACTOR = _pow(HLGTH, ALFA_[oALFA] + 1.0)
        RESULT_[oRESULT] = 0.0
        ABSERR_[oABSERR] = 0.0
        RES12 = 0.0
        RES24 = 0.0
        if INTEGR_[oINTEGR] > 2:
            FVAL[0] = FVAL[0]*log(FIX - HLGTH)
            FVAL[12] = FVAL[12]*log(FIX)
            FVAL[24] = FVAL[24]*log(FIX + HLGTH)
            for I in range(2, 13):
                U = HLGTH*X[I-2]
                ISYM = 26 - I
                FVAL[I-1] = FVAL[I-1]*log(FIX - U)
                FVAL[ISYM-1] = FVAL[ISYM-1]*log(FIX + U)
            dqcheb((X, 0), (FVAL, 0), (CHEB12, 0), (CHEB24, 0))
            for I in range(1, 14):
                RES12 = RES12 + CHEB12[I-1]*RI_[oRI+I]
                RES24 = RES24 + CHEB24[I-1]*RI_[oRI+I]
            for I in range(14, 26):
                RES24 = RES24 + CHEB24[I-1]*RI_[oRI+I]
            if INTEGR_[oINTEGR] == 3:
                RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
                ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
                return
            DC = log(BR - BL)
            RESULT_[oRESULT] = RES24*DC
            ABSERR_[oABSERR] = abs((RES24 - RES12)*DC)
            RES12 = 0.0
            RES24 = 0.0
            for I in range(1, 14):
                RES12 = RES12 + CHEB12[I-1]*RG_[oRG+I]
                RES24 = RES24 + CHEB24[I-1]*RG_[oRG+I]
            for I in range(14, 26):
                RES24 = RES24 + CHEB24[I-1]*RG_[oRG+I]
            RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
            ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
            return
        dqcheb((X, 0), (FVAL, 0), (CHEB12, 0), (CHEB24, 0))
        for I in range(1, 14):
            RES12 = RES12 + CHEB12[I-1]*RI_[oRI+I]
            RES24 = RES24 + CHEB24[I-1]*RI_[oRI+I]
        for I in range(14, 26):
            RES24 = RES24 + CHEB24[I-1]*RI_[oRI+I]
        if INTEGR_[oINTEGR] == 1:
            RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
            ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
            return
        DC = log(BR - BL)
        RESULT_[oRESULT] = RES24*DC
        ABSERR_[oABSERR] = abs((RES24 - RES12)*DC)
        RES12 = 0.0
        RES24 = 0.0
        for I in range(1, 14):
            RES12 = RES12 + CHEB12[I-1]*RG_[oRG+I]
            RES24 = RES12 + CHEB24[I-1]*RG_[oRG+I]
        for I in range(14, 26):
            RES24 = RES24 + CHEB24[I-1]*RG_[oRG+I]
        RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
        ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
        return
    if BR == B_[oB] and (BETA_[oBETA] != 0.0 or INTEGR_[oINTEGR] == 3 or INTEGR_[oINTEGR] == 4):
        HLGTH = 0.5*(BR - BL)
        CENTR_[0] = 0.5*(BR + BL)
        FIX = CENTR_[0] - A_[oA]
        FVAL[0] = 0.5*_F(([HLGTH + CENTR_[0]], 0))*_pow(FIX + HLGTH, ALFA_[oALFA])
        FVAL[12] = _F((CENTR_, 0))*_pow(FIX, ALFA_[oALFA])
        FVAL[24] = 0.5*_F(([CENTR_[0] - HLGTH], 0))*_pow(FIX - HLGTH, ALFA_[oALFA])
        for I in range(2, 13):
            U = HLGTH*X[I-2]
            ISYM = 26 - I
            FVAL[I-1] = _F(([U + CENTR_[0]], 0))*_pow(FIX + U, ALFA_[oALFA])
            FVAL[ISYM-1] = _F(([CENTR_[0] - U], 0))*_pow(FIX - U, ALFA_[oALFA])
        FACTOR = _pow(HLGTH, BETA_[oBETA] + 1.0)
        RESULT_[oRESULT] = 0.0
        ABSERR_[oABSERR] = 0.0
        RES12 = 0.0
        RES24 = 0.0
        if INTEGR_[oINTEGR] == 2 or INTEGR_[oINTEGR] == 4:
            FVAL[0] = FVAL[0]*log(FIX + HLGTH)
            FVAL[12] = FVAL[12]*log(FIX)
            FVAL[24] = FVAL[24]*log(FIX - HLGTH)
            for I in range(2, 13):
                U = HLGTH*X[I-2]
                ISYM = 26 - I
                FVAL[I-1] = FVAL[I-1]*log(U + FIX)
                FVAL[ISYM-1] = FVAL[ISYM-1]*log(FIX - U)
            dqcheb((X, 0), (FVAL, 0), (CHEB12, 0), (CHEB24, 0))
            for I in range(1, 14):
                RES12 = RES12 + CHEB12[I-1]*RJ_[oRJ+I]
                RES24 = RES24 + CHEB24[I-1]*RJ_[oRJ+I]
            for I in range(14, 26):
                RES24 = RES24 + CHEB24[I-1]*RJ_[oRJ+I]
            if INTEGR_[oINTEGR] == 2:
                RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
                ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
                return
            DC = log(BR - BL)
            RESULT_[oRESULT] = RES24*DC
            ABSERR_[oABSERR] = abs((RES24 - RES12)*DC)
            RES12 = 0.0
            RES24 = 0.0
            for I in range(1, 14):
                RES12 = RES12 + CHEB12[I-1]*RH_[oRH+I]
                RES24 = RES24 + CHEB24[I-1]*RH_[oRH+I]
            for I in range(14, 26):
                RES24 = RES24 + CHEB24[I-1]*RH_[oRH+I]
            RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
            ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
            return
        dqcheb((X, 0), (FVAL, 0), (CHEB12, 0), (CHEB24, 0))
        for I in range(1, 14):
            RES12 = RES12 + CHEB12[I-1]*RJ_[oRJ+I]
            RES24 = RES24 + CHEB24[I-1]*RJ_[oRJ+I]
        for I in range(14, 26):
            RES24 = RES24 + CHEB24[I-1]*RJ_[oRJ+I]
        if INTEGR_[oINTEGR] == 1:
            RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
            ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
            return
        DC = log(BR - BL)
        RESULT_[oRESULT] = RES24*DC
        ABSERR_[oABSERR] = abs((RES24 - RES12)*DC)
        RES12 = 0.0
        RES24 = 0.0
        for I in range(1, 14):
            RES12 = RES12 + CHEB12[I-1]*RH_[oRH+I]
            RES24 = RES24 + CHEB24[I-1]*RH_[oRH+I]
        for I in range(14, 26):
            RES24 = RES24 + CHEB24[I-1]*RH_[oRH+I]
        RESULT_[oRESULT] = (RESULT_[oRESULT] + RES24)*FACTOR
        ABSERR_[oABSERR] = (ABSERR_[oABSERR] + abs(RES24 - RES12))*FACTOR
        return
    dqk15w(_F, dqwgts, _A, _B, _ALFA, _BETA, _INTEGR, _BL, _BR, _RESULT, _ABSERR, (RESABS_, 0), _RESASC)
    NEV_[oNEV] = 15
    return
