J_ = [1]
DELTAM = [0.0]*20
DELTAP = [0.0]*20

def dfspvn(_T, _JHIGH, _INDEX, _X, _ILEFT, _VNIKX):
    """Subsidiary to DFC"""
    JHIGH = _JHIGH[0][_JHIGH[1]]
    INDEX = _INDEX[0][_INDEX[1]]
    X = _X[0][_X[1]]
    ILEFT = _ILEFT[0][_ILEFT[1]]
    IPJ = IMJP1 = JP1 = L = JP1ML = 0
    VMPREV = VM = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    VNIKX_, oVNIKX_ = _VNIKX
    oVNIKX = oVNIKX_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            _t2 = INDEX
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 20
                continue
            _p1 = 10
        if _p1 == 10:
            J_[0] = 1
            VNIKX_[oVNIKX+1] = 1.0
            if J_[0] >= JHIGH:
                return
            _p1 = 20
        if _p1 == 20:
            IPJ = ILEFT + J_[0]
            DELTAP[J_[0]-1] = T_[oT+IPJ] - X
            IMJP1 = ILEFT - J_[0] + 1
            DELTAM[J_[0]-1] = X - T_[oT+IMJP1]
            VMPREV = 0.0
            JP1 = J_[0] + 1
            for L in range(1, J_[0] + 1):
                JP1ML = JP1 - L
                VM = VNIKX_[oVNIKX+L]/(DELTAP[L-1] + DELTAM[JP1ML-1])
                VNIKX_[oVNIKX+L] = VM*DELTAP[L-1] + VMPREV
                VMPREV = VM*DELTAM[JP1ML-1]
            VNIKX_[oVNIKX+JP1] = VMPREV
            J_[0] = JP1
            if J_[0] < JHIGH:
                _p1 = 20
                continue
            return
        break
