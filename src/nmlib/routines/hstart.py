from .._rt import _pow, _sign, sqrt
from .hvnrm import hvnrm

def hstart(_F, _NEQ, _A, _B, _Y, _YPRIME, _ETOL, _MORDER, _SMALL, _BIG, _SPY, _PV, _YP, _SF, _RPAR, _IPAR, _H):
    """Subsidiary to DEABM, DEBDF and DERKF"""
    NEQ = _NEQ[0][_NEQ[1]]
    A_, oA = _A
    B = _B[0][_B[1]]
    MORDER = _MORDER[0][_MORDER[1]]
    SMALL = _SMALL[0][_SMALL[1]]
    BIG = _BIG[0][_BIG[1]]
    H_, oH = _H
    DX = ABSDX = RELPER = YNORM = DA = POWER = WTJ = DELF = DFDXB = YPNORM = FBND = DFDUB = 0.0
    DELX = DELXB = DELY = DY = YDPB = SRYDPB = 0.0
    J = ICASE = LK = K = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
    ETOL_, oETOL_ = _ETOL
    oETOL = oETOL_ - 1
    SPY_, oSPY_ = _SPY
    oSPY = oSPY_ - 1
    PV_, oPV_ = _PV
    oPV = oPV_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    SF_, oSF_ = _SF
    oSF = oSF_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            DX = B - A_[oA]
            ABSDX = abs(DX)
            RELPER = _pow(SMALL, 0.375)
            YNORM = hvnrm(_Y, _NEQ)
            DA = _sign(max(min(RELPER*abs(A_[oA]), ABSDX), 100.0*SMALL*abs(A_[oA])), DX)
            if DA == 0.0:
                DA = RELPER*DX
            _F(([A_[oA] + DA], 0), _Y, _SF, _RPAR, _IPAR)
            if MORDER != 1:
                POWER = 2.0/(MORDER + 1)
                for J in range(1, NEQ + 1):
                    WTJ = _pow(ETOL_[oETOL+J], POWER)
                    SPY_[oSPY+J] = SF_[oSF+J]/WTJ
                    YP_[oYP+J] = YPRIME_[oYPRIME+J]/WTJ
                    PV_[oPV+J] = SPY_[oSPY+J] - YP_[oYP+J]
            else:
                for J in range(1, NEQ + 1):
                    SPY_[oSPY+J] = SF_[oSF+J]/ETOL_[oETOL+J]
                    YP_[oYP+J] = YPRIME_[oYPRIME+J]/ETOL_[oETOL+J]
                    PV_[oPV+J] = SPY_[oSPY+J] - YP_[oYP+J]
            DELF = hvnrm(_PV, _NEQ)
            DFDXB = BIG
            if DELF < BIG*abs(DA):
                DFDXB = DELF/abs(DA)
            YPNORM = hvnrm(_YP, _NEQ)
            FBND = max(hvnrm(_SPY, _NEQ), YPNORM)
            if YPNORM != 0.0:
                ICASE = 1
                for J in range(1, NEQ + 1):
                    SPY_[oSPY+J] = YPRIME_[oYPRIME+J]
                    YP_[oYP+J] = YPRIME_[oYPRIME+J]
            else:
                ICASE = 2
                for J in range(1, NEQ + 1):
                    SPY_[oSPY+J] = YPRIME_[oYPRIME+J]
                    YP_[oYP+J] = ETOL_[oETOL+J]
            DFDUB = 0.0
            LK = min(NEQ + 1, 3)
            for K in range(1, LK + 1):
                YPNORM = hvnrm(_YP, _NEQ)
                if not (ICASE == 1 or ICASE == 3):
                    DELX = _sign(1.0, DX)
                else:
                    DELX = DX
                    if not abs(DELX)*YPNORM >= RELPER*YNORM:
                        DELXB = BIG
                        if RELPER*YNORM < BIG*YPNORM:
                            DELXB = RELPER*YNORM/YPNORM
                        DELX = _sign(DELXB, DX)
                    for J in range(1, NEQ + 1):
                        if abs(DELX*YP_[oYP+J]) > ETOL_[oETOL+J]:
                            DELX = _sign(ETOL_[oETOL+J]/YP_[oYP+J], DX)
                for J in range(1, NEQ + 1):
                    PV_[oPV+J] = Y_[oY+J] + DELX*YP_[oYP+J]
                if K != 2:
                    _F(_A, _PV, _YP, _RPAR, _IPAR)
                    for J in range(1, NEQ + 1):
                        PV_[oPV+J] = YP_[oYP+J] - YPRIME_[oYPRIME+J]
                else:
                    _F(([A_[oA] + DA], 0), _PV, _YP, _RPAR, _IPAR)
                    for J in range(1, NEQ + 1):
                        PV_[oPV+J] = YP_[oYP+J] - SF_[oSF+J]
                if MORDER != 1:
                    for J in range(1, NEQ + 1):
                        YP_[oYP+J] = YP_[oYP+J]/_pow(ETOL_[oETOL+J], POWER)
                else:
                    for J in range(1, NEQ + 1):
                        YP_[oYP+J] = YP_[oYP+J]/ETOL_[oETOL+J]
                FBND = max(FBND, hvnrm(_YP, _NEQ))
                DELF = hvnrm(_PV, _NEQ)
                if DELF != 0.0:
                    DELY = abs(DELX)*YPNORM
                    if DELF >= BIG*DELY:
                        _p1 = 270
                        _j = 270
                        break
                    DFDUB = max(DFDUB, DELF/DELY)
                if K == LK:
                    _p1 = 280
                    _j = 280
                    break
                for J in range(1, NEQ + 1):
                    if K != LK - 1:
                        ICASE = 3
                        DY = abs(PV_[oPV+J])
                        if DY == 0.0:
                            DY = max(DELF, ETOL_[oETOL+J])
                    else:
                        ICASE = 4
                        DY = max(RELPER*abs(Y_[oY+J]), ETOL_[oETOL+J])
                    if SPY_[oSPY+J] == 0.0:
                        SPY_[oSPY+J] = YP_[oYP+J]
                    if SPY_[oSPY+J] != 0.0:
                        DY = _sign(DY, SPY_[oSPY+J])
                    YP_[oYP+J] = DY
            if _j:
                _j = 0; continue
            _p1 = 270
        if _p1 == 270:
            DFDUB = BIG
            _p1 = 280
        if _p1 == 280:
            YDPB = DFDXB + DFDUB*FBND
            H_[oH] = ABSDX
            if YDPB != 0.0 or FBND != 0.0:
                if YDPB == 0.0:
                    if 1.0 < FBND*ABSDX:
                        H_[oH] = 1.0/FBND
                    _p1 = 310
                    continue
                SRYDPB = sqrt(0.5*YDPB)
                if 1.0 < SRYDPB*ABSDX:
                    H_[oH] = 1.0/SRYDPB
            _p1 = 310
        if _p1 == 310:
            if H_[oH]*DFDUB > 1.0:
                H_[oH] = 1.0/DFDUB
            H_[oH] = max(H_[oH], 100.0*SMALL*abs(A_[oA]))
            if H_[oH] == 0.0:
                H_[oH] = SMALL*abs(B)
            H_[oH] = _sign(H_[oH], DX)
            return
        break
