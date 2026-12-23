from .._rt import _idiv, _pow
from .ddajac import ddajac
from .ddanrm import ddanrm
from .ddaslv import ddaslv

MAXIT = 10
MJAC = 5
DAMP = 0.75

def ddaini(_X, _Y, _YPRIME, _NEQ, _RES, _JAC, _H, _WT, _IDID, _RPAR, _IPAR, _PHI, _DELTA, _E, _WM, _IWM, _HMIN, _UROUND, _NONNEG, _NTEMP):
    """Initialization routine for DDASSL."""
    X_, oX = _X
    NEQ = _NEQ[0][_NEQ[1]]
    H_, oH = _H
    IDID_, oIDID = _IDID
    HMIN = _HMIN[0][_HMIN[1]]
    UROUND = _UROUND[0][_UROUND[1]]
    NONNEG = _NONNEG[0][_NONNEG[1]]
    NTEMP = _NTEMP[0][_NTEMP[1]]
    IER_ = [0]
    IRES_ = [0]
    CJ_ = [0.0]
    I = JCALC = M = NCF = NEF = NSF = 0
    DELNRM = ERR = OLDNRM = R = RATE = S = XOLD = YNORM = 0.0
    CONVGD = False
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
    WT_, oWT_ = _WT
    oWT = oWT_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    PHI_, oPHI_ = _PHI
    s1PHI = NEQ
    oPHI = oPHI_ - s1PHI - 1
    DELTA_, oDELTA_ = _DELTA
    oDELTA = oDELTA_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    WM_, oWM_ = _WM
    oWM = oWM_ - 1
    IWM_, oIWM_ = _IWM
    oIWM = oIWM_ - 1
    _j = 0
    IDID_[oIDID] = 1
    NEF = 0
    NCF = 0
    NSF = 0
    XOLD = X_[oX]
    YNORM = ddanrm(_NEQ, _Y, _WT, _RPAR, _IPAR)
    for I in range(1, NEQ + 1):
        PHI_[oPHI+I+s1PHI] = Y_[oY+I]
        PHI_[oPHI+I+2*s1PHI] = YPRIME_[oYPRIME+I]
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                CJ_[0] = 1.0/H_[oH]
                X_[oX] = X_[oX] + H_[oH]
                for I in range(1, NEQ + 1):
                    Y_[oY+I] = Y_[oY+I] + H_[oH]*YPRIME_[oYPRIME+I]
                JCALC = -1
                M = 0
                CONVGD = True
                while True:
                    IWM_[oIWM+12] = IWM_[oIWM+12] + 1
                    IRES_[0] = 0
                    _RES(_X, _Y, _YPRIME, _DELTA, (IRES_, 0), _RPAR, _IPAR)
                    if not IRES_[0] < 0:
                        _p2 = 0
                        while True:
                            if _p2 == 0:
                                if JCALC == -1:
                                    IWM_[oIWM+13] = IWM_[oIWM+13] + 1
                                    JCALC = 0
                                    ddajac(_NEQ, _X, _Y, _YPRIME, _DELTA, (CJ_, 0), _H, (IER_, 0), _WT, _E, _WM, _IWM, _RES, (IRES_, 0), _UROUND, _JAC, _RPAR, _IPAR, _NTEMP)
                                    S = 1000000.0
                                    if IRES_[0] < 0:
                                        _p1 = 430
                                        _j = 430
                                        break
                                    if IER_[0] != 0:
                                        _p1 = 430
                                        _j = 430
                                        break
                                    NSF = 0
                                for I in range(1, NEQ + 1):
                                    DELTA_[oDELTA+I] = DELTA_[oDELTA+I]*DAMP
                                ddaslv(_NEQ, _DELTA, _WM, _IWM)
                                for I in range(1, NEQ + 1):
                                    Y_[oY+I] = Y_[oY+I] - DELTA_[oDELTA+I]
                                    YPRIME_[oYPRIME+I] = YPRIME_[oYPRIME+I] - CJ_[0]*DELTA_[oDELTA+I]
                                DELNRM = ddanrm(_NEQ, _DELTA, _WT, _RPAR, _IPAR)
                                if not DELNRM <= 100.0*UROUND*YNORM:
                                    if not M > 0:
                                        OLDNRM = DELNRM
                                    else:
                                        RATE = _pow(DELNRM/OLDNRM, 1.0/M)
                                        if RATE > 0.9:
                                            _p1 = 430
                                            _j = 430
                                            break
                                        S = RATE/(1.0 - RATE)
                                    if S*DELNRM <= 0.33:
                                        _p2 = 400
                                        continue
                                    M = M + 1
                                    if M >= MAXIT:
                                        _p1 = 430
                                        _j = 430
                                        break
                                    if _idiv(M, MJAC)*MJAC == M:
                                        JCALC = -1
                                    _j = 300
                                    break
                                _p2 = 400
                            if _p2 == 400:
                                if NONNEG == 0:
                                    _p1 = 450
                                    _j = 450
                                    break
                                for I in range(1, NEQ + 1):
                                    DELTA_[oDELTA+I] = min(Y_[oY+I], 0.0)
                                DELNRM = ddanrm(_NEQ, _DELTA, _WT, _RPAR, _IPAR)
                                if DELNRM > 0.33:
                                    _p1 = 430
                                    _j = 430
                                    break
                                for I in range(1, NEQ + 1):
                                    Y_[oY+I] = Y_[oY+I] - DELTA_[oDELTA+I]
                                    YPRIME_[oYPRIME+I] = YPRIME_[oYPRIME+I] - CJ_[0]*DELTA_[oDELTA+I]
                                _p1 = 450
                                _j = 450
                                break
                            break
                        if _j in (300,):
                            _j = 0; continue
                        if _j: break
                    break
                if _j:
                    _j = 0; continue
                _p1 = 430
            if _p1 == 430:
                CONVGD = False
                _p1 = 450
            if _p1 == 450:
                if CONVGD:
                    for I in range(1, NEQ + 1):
                        E_[oE+I] = Y_[oY+I] - PHI_[oPHI+I+s1PHI]
                    ERR = ddanrm(_NEQ, _E, _WT, _RPAR, _IPAR)
                    if ERR <= 1.0:
                        return
                X_[oX] = XOLD
                for I in range(1, NEQ + 1):
                    Y_[oY+I] = PHI_[oPHI+I+s1PHI]
                    YPRIME_[oYPRIME+I] = PHI_[oPHI+I+2*s1PHI]
                if not CONVGD:
                    if IER_[0] != 0:
                        NSF = NSF + 1
                        H_[oH] = H_[oH]*0.25
                        if NSF < 3 and abs(H_[oH]) >= HMIN:
                            _p1 = 690
                            continue
                        IDID_[oIDID] = -12
                        return
                    if not IRES_[0] > -2:
                        IDID_[oIDID] = -12
                        return
                    NCF = NCF + 1
                    H_[oH] = H_[oH]*0.25
                    if NCF < 10 and abs(H_[oH]) >= HMIN:
                        _p1 = 690
                        continue
                    IDID_[oIDID] = -12
                    return
                NEF = NEF + 1
                R = 0.9/(2.0*ERR + 0.0001)
                R = max(0.1, min(0.5, R))
                H_[oH] = H_[oH]*R
                if not (abs(H_[oH]) >= HMIN and NEF < 10):
                    IDID_[oIDID] = -12
                    return
                _p1 = 690
            if _p1 == 690:
                _j = 200
                break
            break
        if _j:
            _j = 0; continue
        break
