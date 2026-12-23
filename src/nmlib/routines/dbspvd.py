from .._rt import _idiv
from .dbspvn import dbspvn
from .xermsg import xermsg

def dbspvd(_T, _K, _NDERIV, _X, _ILEFT, _LDVNIK, _VNIKX, _WORK):
    """Calculate the value and all derivatives of order less than NDERIV of all basis functions which do not vanish at X."""
    K = _K[0][_K[1]]
    NDERIV = _NDERIV[0][_NDERIV[1]]
    X = _X[0][_X[1]]
    ILEFT = _ILEFT[0][_ILEFT[1]]
    LDVNIK = _LDVNIK[0][_LDVNIK[1]]
    IWORK_ = [0]
    I = IDERIV = IPKMD = J = JJ = JLOW = JM = JP1MID = KMD = KP1 = L = M = 0
    MHIGH = 0
    FACTOR = FKMD = V = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    VNIKX_, oVNIKX_ = _VNIKX
    s1VNIKX = LDVNIK
    oVNIKX = oVNIKX_ - s1VNIKX - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    if K < 1:
        xermsg((['SLATEC'], 0), (['DBSPVD'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if NDERIV < 1 or NDERIV > K:
        xermsg((['SLATEC'], 0), (['DBSPVD'], 0), (['NDERIV DOES NOT SATISFY 1.LE.NDERIV.LE.K'], 0), ([2], 0), ([1], 0))
        return
    if LDVNIK < K:
        xermsg((['SLATEC'], 0), (['DBSPVD'], 0), (['LDVNIK DOES NOT SATISFY LDVNIK.GE.K'], 0), ([2], 0), ([1], 0))
        return
    IDERIV = NDERIV
    KP1 = K + 1
    JJ = KP1 - IDERIV
    dbspvn(_T, ([JJ], 0), _K, ([1], 0), _X, _ILEFT, _VNIKX, _WORK, (IWORK_, 0))
    if IDERIV == 1:
        return
    MHIGH = IDERIV
    for M in range(2, MHIGH + 1):
        JP1MID = 1
        _r1 = range(IDERIV, K + 1)
        for J in _r1:
            VNIKX_[oVNIKX+J+IDERIV*s1VNIKX] = VNIKX_[oVNIKX+JP1MID+s1VNIKX]
            JP1MID = JP1MID + 1
        else: J = _r1.start + len(_r1)*_r1.step
        IDERIV = IDERIV - 1
        JJ = KP1 - IDERIV
        dbspvn(_T, ([JJ], 0), _K, ([2], 0), _X, _ILEFT, _VNIKX, _WORK, (IWORK_, 0))
    JM = _idiv(KP1*(KP1 + 1), 2)
    _r2 = range(1, JM + 1)
    for L in _r2:
        WORK_[oWORK+L] = 0.0
    else: L = _r2.start + len(_r2)*_r2.step
    L = 2
    J = 0
    _r3 = range(1, K + 1)
    for I in _r3:
        J = J + L
        WORK_[oWORK+J] = 1.0
        L = L + 1
    else: I = _r3.start + len(_r3)*_r3.step
    KMD = K
    for M in range(2, MHIGH + 1):
        KMD = KMD - 1
        FKMD = float(KMD)
        I = ILEFT
        J = K
        JJ = _idiv(J*(J + 1), 2)
        JM = JJ - J
        for LDUMMY in range(1, KMD + 1):
            IPKMD = I + KMD
            FACTOR = FKMD/(T_[oT+IPKMD] - T_[oT+I])
            _r4 = range(1, J + 1)
            for L in _r4:
                WORK_[oWORK+L + JJ] = (WORK_[oWORK+L + JJ] - WORK_[oWORK+L + JM])*FACTOR
            else: L = _r4.start + len(_r4)*_r4.step
            I = I - 1
            J = J - 1
            JJ = JM
            JM = JM - J
        _r5 = range(1, K + 1)
        for I in _r5:
            V = 0.0
            JLOW = max(I, M)
            JJ = _idiv(JLOW*(JLOW + 1), 2)
            _r6 = range(JLOW, K + 1)
            for J in _r6:
                V = WORK_[oWORK+I + JJ]*VNIKX_[oVNIKX+J+M*s1VNIKX] + V
                JJ = JJ + J + 1
            else: J = _r6.start + len(_r6)*_r6.step
            VNIKX_[oVNIKX+I+M*s1VNIKX] = V
        else: I = _r5.start + len(_r5)*_r5.step
    return
