from .._rt import _idiv
from .dbspvn import dbspvn
from .dintrv import dintrv
from .xermsg import xermsg

def dbspev(_T, _AD, _N, _K, _NDERIV, _X, _INEV, _SVALUE, _WORK):
    """Calculate the value of the spline and its derivatives from the B-representation."""
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    NDERIV = _NDERIV[0][_NDERIV[1]]
    X = _X[0][_X[1]]
    INEV_, oINEV = _INEV
    I_ = [0]
    IWORK_ = [0]
    MFLAG_ = [0]
    ID = JJ = KP1 = KP1MN = L = LEFT = LL = 0
    SUM = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    AD_, oAD_ = _AD
    oAD = oAD_ - 1
    SVALUE_, oSVALUE_ = _SVALUE
    oSVALUE = oSVALUE_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    if K < 1:
        xermsg((['SLATEC'], 0), (['DBSPEV'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if N < K:
        xermsg((['SLATEC'], 0), (['DBSPEV'], 0), (['N DOES NOT SATISFY N.GE.K'], 0), ([2], 0), ([1], 0))
        return
    if NDERIV < 1 or NDERIV > K:
        xermsg((['SLATEC'], 0), (['DBSPEV'], 0), (['NDERIV DOES NOT SATISFY 1.LE.NDERIV.LE.K'], 0), ([2], 0), ([1], 0))
        return
    ID = NDERIV
    dintrv(_T, ([N + 1], 0), _X, _INEV, (I_, 0), (MFLAG_, 0))
    if X < T_[oT+K]:
        xermsg((['SLATEC'], 0), (['DBSPEV'], 0), (['X IS NOT IN T(K).LE.X.LE.T(N+1)'], 0), ([2], 0), ([1], 0))
        return
    if MFLAG_[0] != 0:
        if X > T_[oT+I_[0]]:
            xermsg((['SLATEC'], 0), (['DBSPEV'], 0), (['X IS NOT IN T(K).LE.X.LE.T(N+1)'], 0), ([2], 0), ([1], 0))
            return
        while True:
            if I_[0] == K:
                xermsg((['SLATEC'], 0), (['DBSPEV'], 0), (['A LEFT LIMITING VALUE CANNOT BE OBTAINED AT T(K)'], 0), ([2], 0), ([1], 0))
                return
            I_[0] = I_[0] - 1
            if X == T_[oT+I_[0]]:
                continue
            break
    KP1MN = K + 1 - ID
    KP1 = K + 1
    dbspvn(_T, ([KP1MN], 0), _K, ([1], 0), _X, (I_, 0), (WORK_, oWORK+1), (WORK_, oWORK+KP1), (IWORK_, 0))
    JJ = _idiv((N + N - ID + 2)*(ID - 1), 2)
    while True:
        LEFT = I_[0] - KP1MN
        SUM = 0.0
        LL = LEFT + JJ + 2 - ID
        for L in range(1, KP1MN + 1):
            SUM = SUM + WORK_[oWORK+L]*AD_[oAD+LL]
            LL = LL + 1
        SVALUE_[oSVALUE+ID] = SUM
        ID = ID - 1
        if ID == 0:
            return
        JJ = JJ - (N - ID + 1)
        KP1MN = KP1MN + 1
        dbspvn(_T, ([KP1MN], 0), _K, ([2], 0), _X, (I_, 0), (WORK_, oWORK+1), (WORK_, oWORK+KP1), (IWORK_, 0))
        continue
