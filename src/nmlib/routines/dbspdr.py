from .xermsg import xermsg

def dbspdr(_T, _A, _N, _K, _NDERIV, _AD):
    """Use the B-representation to construct a divided difference table preparatory to a (right) derivative calculation."""
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    NDERIV = _NDERIV[0][_NDERIV[1]]
    I = ID = II = IPKMID = JJ = JM = KMID = 0
    DIFF = FKMID = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    AD_, oAD_ = _AD
    oAD = oAD_ - 1
    if K < 1:
        xermsg((['SLATEC'], 0), (['DBSPDR'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if N < K:
        xermsg((['SLATEC'], 0), (['DBSPDR'], 0), (['N DOES NOT SATISFY N.GE.K'], 0), ([2], 0), ([1], 0))
        return
    if NDERIV < 1 or NDERIV > K:
        xermsg((['SLATEC'], 0), (['DBSPDR'], 0), (['NDERIV DOES NOT SATISFY 1.LE.NDERIV.LE.K'], 0), ([2], 0), ([1], 0))
        return
    for I in range(1, N + 1):
        AD_[oAD+I] = A_[oA+I]
    if NDERIV == 1:
        return
    KMID = K
    JJ = N
    JM = 0
    for ID in range(2, NDERIV + 1):
        KMID = KMID - 1
        FKMID = float(KMID)
        II = 1
        for I in range(ID, N + 1):
            IPKMID = I + KMID
            DIFF = T_[oT+IPKMID] - T_[oT+I]
            if DIFF != 0.0:
                AD_[oAD+II + JJ] = (AD_[oAD+II + JM+1] - AD_[oAD+II + JM])/DIFF*FKMID
            II = II + 1
        JM = JJ
        JJ = JJ + N - ID + 1
    return
