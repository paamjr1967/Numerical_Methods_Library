def dfehl(_DF, _NEQ, _T, _Y, _H, _YP, _F1, _F2, _F3, _F4, _F5, _YS, _RPAR, _IPAR):
    """Subsidiary to DDERKF"""
    NEQ = _NEQ[0][_NEQ[1]]
    T = _T[0][_T[1]]
    H = _H[0][_H[1]]
    K = 0
    CH = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    F1_, oF1_ = _F1
    oF1 = oF1_ - 1
    F2_, oF2_ = _F2
    oF2 = oF2_ - 1
    F3_, oF3_ = _F3
    oF3 = oF3_ - 1
    F4_, oF4_ = _F4
    oF4 = oF4_ - 1
    F5_, oF5_ = _F5
    oF5 = oF5_ - 1
    YS_, oYS_ = _YS
    oYS = oYS_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    CH = H/4.0
    for K in range(1, NEQ + 1):
        YS_[oYS+K] = Y_[oY+K] + CH*YP_[oYP+K]
    _DF(([T + CH], 0), _YS, _F1, _RPAR, _IPAR)
    CH = 3.0*H/32.0
    for K in range(1, NEQ + 1):
        YS_[oYS+K] = Y_[oY+K] + CH*(YP_[oYP+K] + 3.0*F1_[oF1+K])
    _DF(([T + 3.0*H/8.0], 0), _YS, _F2, _RPAR, _IPAR)
    CH = H/2197.0
    for K in range(1, NEQ + 1):
        YS_[oYS+K] = Y_[oY+K] + CH*(1932.0*YP_[oYP+K] + (7296.0*F2_[oF2+K] - 7200.0*F1_[oF1+K]))
    _DF(([T + 12.0*H/13.0], 0), _YS, _F3, _RPAR, _IPAR)
    CH = H/4104.0
    for K in range(1, NEQ + 1):
        YS_[oYS+K] = Y_[oY+K] + CH*(8341.0*YP_[oYP+K] - 845.0*F3_[oF3+K] + (29440.0*F2_[oF2+K] - 32832.0*F1_[oF1+K]))
    _DF(([T + H], 0), _YS, _F4, _RPAR, _IPAR)
    CH = H/20520.0
    for K in range(1, NEQ + 1):
        YS_[oYS+K] = Y_[oY+K] + CH*(-(6080.0*YP_[oYP+K]) + (9295.0*F3_[oF3+K] - 5643.0*F4_[oF4+K]) + (41040.0*F1_[oF1+K] - 28352.0*F2_[oF2+K]))
    _DF(([T + H/2.0], 0), _YS, _F5, _RPAR, _IPAR)
    CH = H/7618050.0
    for K in range(1, NEQ + 1):
        YS_[oYS+K] = Y_[oY+K] + CH*(902880.0*YP_[oYP+K] + (3855735.0*F3_[oF3+K] - 1371249.0*F4_[oF4+K]) + (3953664.0*F2_[oF2+K] + 277020.0*F5_[oF5+K]))
    return
