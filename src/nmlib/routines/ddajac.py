from .._rt import _drange, _idiv, _sign, sqrt
from .dgbfa import dgbfa
from .dgefa import dgefa

def ddajac(_NEQ, _X, _Y, _YPRIME, _DELTA, _CJ, _H, _IER, _WT, _E, _WM, _IWM, _RES, _IRES, _UROUND, _JAC, _RPAR, _IPAR, _NTEMP):
    """Compute the iteration matrix for DDASSL and form the LU-decomposition."""
    NEQ = _NEQ[0][_NEQ[1]]
    X_, oX = _X
    CJ_, oCJ = _CJ
    H = _H[0][_H[1]]
    IER_, oIER = _IER
    IRES_, oIRES = _IRES
    UROUND = _UROUND[0][_UROUND[1]]
    NTEMP = _NTEMP[0][_NTEMP[1]]
    I = I1 = I2 = II = IPSAVE = ISAVE = J = K = L = LENPD = MBA = MBAND = 0
    MEB1 = MEBAND = MSAVE = MTYPE = N = NPDM1 = NROW = 0
    DEL = DELINV = SQUR = YPSAVE = YSAVE = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YPRIME_, oYPRIME_ = _YPRIME
    oYPRIME = oYPRIME_ - 1
    DELTA_, oDELTA_ = _DELTA
    oDELTA = oDELTA_ - 1
    WT_, oWT_ = _WT
    oWT = oWT_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    WM_, oWM_ = _WM
    oWM = oWM_ - 1
    IWM_, oIWM_ = _IWM
    oIWM = oIWM_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IER_[oIER] = 0
            NPDM1 = 1 - 1
            MTYPE = IWM_[oIWM+4]
            _t2 = MTYPE
            if _t2 == 1:
                _p1 = 100
                continue
            if _t2 == 2:
                _p1 = 200
                continue
            if _t2 == 3:
                _p1 = 300
                continue
            if _t2 == 4:
                _p1 = 400
                continue
            if _t2 == 5:
                _p1 = 500
                continue
            _p1 = 100
        if _p1 == 100:
            LENPD = NEQ*NEQ
            for I in range(1, LENPD + 1):
                WM_[oWM+NPDM1 + I] = 0.0
            _JAC(_X, _Y, _YPRIME, (WM_, oWM+1), _CJ, _RPAR, _IPAR)
            dgefa((WM_, oWM+1), _NEQ, _NEQ, (IWM_, oIWM+21), _IER)
            return
        if _p1 == 200:
            IRES_[oIRES] = 0
            NROW = NPDM1
            SQUR = sqrt(UROUND)
            for I in range(1, NEQ + 1):
                DEL = SQUR*max(abs(Y_[oY+I]), abs(H*YPRIME_[oYPRIME+I]), abs(WT_[oWT+I]))
                DEL = _sign(DEL, H*YPRIME_[oYPRIME+I])
                DEL = Y_[oY+I] + DEL - Y_[oY+I]
                YSAVE = Y_[oY+I]
                YPSAVE = YPRIME_[oYPRIME+I]
                Y_[oY+I] = Y_[oY+I] + DEL
                YPRIME_[oYPRIME+I] = YPRIME_[oYPRIME+I] + CJ_[oCJ]*DEL
                _RES(_X, _Y, _YPRIME, _E, _IRES, _RPAR, _IPAR)
                if IRES_[oIRES] < 0:
                    return
                DELINV = 1.0/DEL
                for L in range(1, NEQ + 1):
                    WM_[oWM+NROW + L] = (E_[oE+L] - DELTA_[oDELTA+L])*DELINV
                NROW = NROW + NEQ
                Y_[oY+I] = YSAVE
                YPRIME_[oYPRIME+I] = YPSAVE
            dgefa((WM_, oWM+1), _NEQ, _NEQ, (IWM_, oIWM+21), _IER)
            return
        if _p1 == 300:
            return
        if _p1 == 400:
            LENPD = (2*IWM_[oIWM+1] + IWM_[oIWM+2] + 1)*NEQ
            for I in range(1, LENPD + 1):
                WM_[oWM+NPDM1 + I] = 0.0
            _JAC(_X, _Y, _YPRIME, (WM_, oWM+1), _CJ, _RPAR, _IPAR)
            MEBAND = 2*IWM_[oIWM+1] + IWM_[oIWM+2] + 1
            dgbfa((WM_, oWM+1), ([MEBAND], 0), _NEQ, (IWM_, oIWM+1), (IWM_, oIWM+2), (IWM_, oIWM+21), _IER)
            return
        if _p1 == 500:
            MBAND = IWM_[oIWM+1] + IWM_[oIWM+2] + 1
            MBA = min(MBAND, NEQ)
            MEBAND = MBAND + IWM_[oIWM+1]
            MEB1 = MEBAND - 1
            MSAVE = _idiv(NEQ, MBAND) + 1
            ISAVE = NTEMP - 1
            IPSAVE = ISAVE + MSAVE
            IRES_[oIRES] = 0
            SQUR = sqrt(UROUND)
            for J in range(1, MBA + 1):
                for N in _drange(J, NEQ, MBAND):
                    K = _idiv(N - J, MBAND) + 1
                    WM_[oWM+ISAVE + K] = Y_[oY+N]
                    WM_[oWM+IPSAVE + K] = YPRIME_[oYPRIME+N]
                    DEL = SQUR*max(abs(Y_[oY+N]), abs(H*YPRIME_[oYPRIME+N]), abs(WT_[oWT+N]))
                    DEL = _sign(DEL, H*YPRIME_[oYPRIME+N])
                    DEL = Y_[oY+N] + DEL - Y_[oY+N]
                    Y_[oY+N] = Y_[oY+N] + DEL
                    YPRIME_[oYPRIME+N] = YPRIME_[oYPRIME+N] + CJ_[oCJ]*DEL
                _RES(_X, _Y, _YPRIME, _E, _IRES, _RPAR, _IPAR)
                if IRES_[oIRES] < 0:
                    return
                for N in _drange(J, NEQ, MBAND):
                    K = _idiv(N - J, MBAND) + 1
                    Y_[oY+N] = WM_[oWM+ISAVE + K]
                    YPRIME_[oYPRIME+N] = WM_[oWM+IPSAVE + K]
                    DEL = SQUR*max(abs(Y_[oY+N]), abs(H*YPRIME_[oYPRIME+N]), abs(WT_[oWT+N]))
                    DEL = _sign(DEL, H*YPRIME_[oYPRIME+N])
                    DEL = Y_[oY+N] + DEL - Y_[oY+N]
                    DELINV = 1.0/DEL
                    I1 = max(1, N - IWM_[oIWM+2])
                    I2 = min(NEQ, N + IWM_[oIWM+1])
                    II = N*MEB1 - IWM_[oIWM+1] + NPDM1
                    for I in range(I1, I2 + 1):
                        WM_[oWM+II + I] = (E_[oE+I] - DELTA_[oDELTA+I])*DELINV
            dgbfa((WM_, oWM+1), ([MEBAND], 0), _NEQ, (IWM_, oIWM+1), (IWM_, oIWM+2), (IWM_, oIWM+21), _IER)
            return
        break
