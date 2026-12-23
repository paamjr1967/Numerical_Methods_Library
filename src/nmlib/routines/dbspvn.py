from .xermsg import xermsg

def dbspvn(_T, _JHIGH, _K, _INDEX, _X, _ILEFT, _VNIKX, _WORK, _IWORK):
    """Calculate the value of all (possibly) nonzero basis functions at X."""
    JHIGH = _JHIGH[0][_JHIGH[1]]
    K = _K[0][_K[1]]
    INDEX = _INDEX[0][_INDEX[1]]
    X = _X[0][_X[1]]
    ILEFT = _ILEFT[0][_ILEFT[1]]
    IWORK_, oIWORK = _IWORK
    IMJP1 = IPJ = JP1 = JP1ML = L = 0
    VM = VMPREV = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    VNIKX_, oVNIKX_ = _VNIKX
    oVNIKX = oVNIKX_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if K < 1:
                xermsg((['SLATEC'], 0), (['DBSPVN'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
                return
            if JHIGH > K or JHIGH < 1:
                xermsg((['SLATEC'], 0), (['DBSPVN'], 0), (['JHIGH DOES NOT SATISFY 1.LE.JHIGH.LE.K'], 0), ([2], 0), ([1], 0))
                return
            if INDEX < 1 or INDEX > 2:
                xermsg((['SLATEC'], 0), (['DBSPVN'], 0), (['INDEX IS NOT 1 OR 2'], 0), ([2], 0), ([1], 0))
                return
            if X < T_[oT+ILEFT] or X > T_[oT+ILEFT+1]:
                xermsg((['SLATEC'], 0), (['DBSPVN'], 0), (['X DOES NOT SATISFY T(ILEFT).LE.X.LE.T(ILEFT+1)'], 0), ([2], 0), ([1], 0))
                return
            _t2 = INDEX
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 20
                continue
            _p1 = 10
        if _p1 == 10:
            IWORK_[oIWORK] = 1
            VNIKX_[oVNIKX+1] = 1.0
            if IWORK_[oIWORK] >= JHIGH:
                return
            _p1 = 20
        if _p1 == 20:
            IPJ = ILEFT + IWORK_[oIWORK]
            WORK_[oWORK+IWORK_[oIWORK]] = T_[oT+IPJ] - X
            IMJP1 = ILEFT - IWORK_[oIWORK] + 1
            WORK_[oWORK+K + IWORK_[oIWORK]] = X - T_[oT+IMJP1]
            VMPREV = 0.0
            JP1 = IWORK_[oIWORK] + 1
            for L in range(1, IWORK_[oIWORK] + 1):
                JP1ML = JP1 - L
                VM = VNIKX_[oVNIKX+L]/(WORK_[oWORK+L] + WORK_[oWORK+K + JP1ML])
                VNIKX_[oVNIKX+L] = VM*WORK_[oWORK+L] + VMPREV
                VMPREV = VM*WORK_[oWORK+K + JP1ML]
            VNIKX_[oVNIKX+JP1] = VMPREV
            IWORK_[oIWORK] = JP1
            if IWORK_[oIWORK] < JHIGH:
                _p1 = 20
                continue
            return
        break
