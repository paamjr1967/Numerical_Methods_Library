from .dfspvn import dfspvn

def dfspvd(_T, _K, _X, _ILEFT, _VNIKX, _NDERIV):
    """Subsidiary to DFC"""
    K = _K[0][_K[1]]
    X = _X[0][_X[1]]
    ILEFT = _ILEFT[0][_ILEFT[1]]
    NDERIV = _NDERIV[0][_NDERIV[1]]
    IDERIV = I = IDERVM = J = KMD = M = JM1 = IPKMD = L = JLOW = 0
    FKMD = DIFF = V = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    VNIKX_, oVNIKX_ = _VNIKX
    s1VNIKX = K
    oVNIKX = oVNIKX_ - s1VNIKX - 1
    A = [0.0]*400
    dfspvn(_T, ([K + 1 - NDERIV], 0), ([1], 0), _X, _ILEFT, (VNIKX_, oVNIKX+NDERIV+NDERIV*s1VNIKX))
    if NDERIV <= 1:
        return
    IDERIV = NDERIV
    _r1 = range(2, NDERIV + 1)
    for I in _r1:
        IDERVM = IDERIV - 1
        _r2 = range(IDERIV, K + 1)
        for J in _r2:
            VNIKX_[oVNIKX+J+IDERVM*s1VNIKX-1] = VNIKX_[oVNIKX+J+IDERIV*s1VNIKX]
        else: J = _r2.start + len(_r2)*_r2.step
        IDERIV = IDERVM
        dfspvn(_T, ([0], 0), ([2], 0), _X, _ILEFT, (VNIKX_, oVNIKX+IDERIV+IDERIV*s1VNIKX))
    else: I = _r1.start + len(_r1)*_r1.step
    _r3 = range(1, K + 1)
    for I in _r3:
        _r4 = range(1, K + 1)
        for J in _r4:
            A[I+J*20-21] = 0.0
        else: J = _r4.start + len(_r4)*_r4.step
        A[I+I*20-21] = 1.0
    else: I = _r3.start + len(_r3)*_r3.step
    KMD = K
    for M in range(2, NDERIV + 1):
        KMD = KMD - 1
        FKMD = float(KMD)
        I = ILEFT
        J = K
        while True:
            JM1 = J - 1
            IPKMD = I + KMD
            DIFF = T_[oT+IPKMD] - T_[oT+I]
            if JM1 != 0:
                if DIFF != 0.0:
                    for L in range(1, J + 1):
                        A[L+J*20-21] = (A[L+J*20-21] - A[L+J*20-41])/DIFF*FKMD
                J = JM1
                I = I - 1
                continue
            break
        if DIFF != 0.0:
            A[0] = A[0]/DIFF*FKMD
        _r5 = range(1, K + 1)
        for I in _r5:
            V = 0.0
            JLOW = max(I, M)
            _r6 = range(JLOW, K + 1)
            for J in _r6:
                V = A[I+J*20-21]*VNIKX_[oVNIKX+J+M*s1VNIKX] + V
            else: J = _r6.start + len(_r6)*_r6.step
            VNIKX_[oVNIKX+I+M*s1VNIKX] = V
        else: I = _r5.start + len(_r5)*_r5.step
    return
