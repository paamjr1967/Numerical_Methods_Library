from .._rt import _pow, _sign, log10, sqrt
from .dhvnrm import dhvnrm

def dhstrt(_DF, _NEQ, _A, _B, _Y, _YPRIME, _ETOL, _MORDER, _SMALL, _BIG, _SPY, _PV, _YP, _SF, _RPAR, _IPAR, _H):
    """Subsidiary to DDEABM, DDEBDF and DDERKF"""
    NEQ = _NEQ[0][_NEQ[1]]
    A_, oA = _A
    B = _B[0][_B[1]]
    MORDER = _MORDER[0][_MORDER[1]]
    SMALL = _SMALL[0][_SMALL[1]]
    BIG = _BIG[0][_BIG[1]]
    H_, oH = _H
    J = K = LK = 0
    ABSDX = DA = DELF = DELY = DFDUB = DFDXB = DX = DY = FBND = RELPER = SRYDPB = TOLEXP = 0.0
    TOLMIN = TOLP = TOLSUM = YDPB = 0.0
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
            DA = _sign(max(min(RELPER*abs(A_[oA]), ABSDX), 100.0*SMALL*abs(A_[oA])), DX)
            if DA == 0.0:
                DA = RELPER*DX
            _DF(([A_[oA] + DA], 0), _Y, _SF, _RPAR, _IPAR)
            for J in range(1, NEQ + 1):
                YP_[oYP+J] = SF_[oSF+J] - YPRIME_[oYPRIME+J]
            DELF = dhvnrm(_YP, _NEQ)
            DFDXB = BIG
            if DELF < BIG*abs(DA):
                DFDXB = DELF/abs(DA)
            FBND = dhvnrm(_SF, _NEQ)
            DELY = RELPER*dhvnrm(_Y, _NEQ)
            if DELY == 0.0:
                DELY = RELPER
            DELY = _sign(DELY, DX)
            DELF = dhvnrm(_YPRIME, _NEQ)
            FBND = max(FBND, DELF)
            if DELF != 0.0:
                for J in range(1, NEQ + 1):
                    SPY_[oSPY+J] = YPRIME_[oYPRIME+J]
                    YP_[oYP+J] = YPRIME_[oYPRIME+J]
            else:
                for J in range(1, NEQ + 1):
                    SPY_[oSPY+J] = 0.0
                    YP_[oYP+J] = 1.0
                DELF = dhvnrm(_YP, _NEQ)
            DFDUB = 0.0
            LK = min(NEQ + 1, 3)
            for K in range(1, LK + 1):
                for J in range(1, NEQ + 1):
                    PV_[oPV+J] = Y_[oY+J] + DELY*(YP_[oYP+J]/DELF)
                if K != 2:
                    _DF(_A, _PV, _YP, _RPAR, _IPAR)
                    for J in range(1, NEQ + 1):
                        PV_[oPV+J] = YP_[oYP+J] - YPRIME_[oYPRIME+J]
                else:
                    _DF(([A_[oA] + DA], 0), _PV, _YP, _RPAR, _IPAR)
                    for J in range(1, NEQ + 1):
                        PV_[oPV+J] = YP_[oYP+J] - SF_[oSF+J]
                FBND = max(FBND, dhvnrm(_YP, _NEQ))
                DELF = dhvnrm(_PV, _NEQ)
                if DELF >= BIG*abs(DELY):
                    _p1 = 150
                    _j = 150
                    break
                DFDUB = max(DFDUB, DELF/abs(DELY))
                if K == LK:
                    _p1 = 160
                    _j = 160
                    break
                if DELF == 0.0:
                    DELF = 1.0
                for J in range(1, NEQ + 1):
                    if K != 2:
                        DY = abs(PV_[oPV+J])
                        if DY == 0.0:
                            DY = DELF
                    else:
                        DY = Y_[oY+J]
                        if DY == 0.0:
                            DY = DELY/RELPER
                    if SPY_[oSPY+J] == 0.0:
                        SPY_[oSPY+J] = YP_[oYP+J]
                    if SPY_[oSPY+J] != 0.0:
                        DY = _sign(DY, SPY_[oSPY+J])
                    YP_[oYP+J] = DY
                DELF = dhvnrm(_YP, _NEQ)
            if _j:
                _j = 0; continue
            _p1 = 150
        if _p1 == 150:
            DFDUB = BIG
            _p1 = 160
        if _p1 == 160:
            YDPB = DFDXB + DFDUB*FBND
            TOLMIN = BIG
            TOLSUM = 0.0
            for K in range(1, NEQ + 1):
                TOLEXP = log10(ETOL_[oETOL+K])
                TOLMIN = min(TOLMIN, TOLEXP)
                TOLSUM = TOLSUM + TOLEXP
            TOLP = _pow(10.0, 0.5*(TOLSUM/NEQ + TOLMIN)/(MORDER + 1))
            H_[oH] = ABSDX
            if not (YDPB != 0.0 or FBND != 0.0):
                if TOLP < 1.0:
                    H_[oH] = ABSDX*TOLP
            else:
                if YDPB == 0.0:
                    if TOLP < FBND*ABSDX:
                        H_[oH] = TOLP/FBND
                    _p1 = 200
                    continue
                SRYDPB = sqrt(0.5*YDPB)
                if TOLP < SRYDPB*ABSDX:
                    H_[oH] = TOLP/SRYDPB
            _p1 = 200
        if _p1 == 200:
            if H_[oH]*DFDUB > 1.0:
                H_[oH] = 1.0/DFDUB
            H_[oH] = max(H_[oH], 100.0*SMALL*abs(A_[oA]))
            if H_[oH] == 0.0:
                H_[oH] = SMALL*abs(B)
            H_[oH] = _sign(H_[oH], DX)
            return
        break
