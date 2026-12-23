from .dintrv import dintrv
from .xermsg import xermsg

def dbvalu(_T, _A, _N, _K, _IDERIV, _X, _INBV, _WORK):
    """Evaluate the B-representation of a B-spline at X for the function value or any of its derivatives."""
    DBVALU = 0.0
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    IDERIV = _IDERIV[0][_IDERIV[1]]
    X = _X[0][_X[1]]
    INBV_, oINBV = _INBV
    I_ = [0]
    MFLAG_ = [0]
    IDERP1 = IHI = IHMKMJ = ILO = IMK = IMKPJ = IPJ = IP1 = IP1MJ = J = JJ = J1 = 0
    J2 = KMIDER = KMJ = KM1 = KPK = 0
    FKMJ = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    DBVALU = 0.0
    if K < 1:
        xermsg((['SLATEC'], 0), (['DBVALU'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return DBVALU
    if N < K:
        xermsg((['SLATEC'], 0), (['DBVALU'], 0), (['N DOES NOT SATISFY N.GE.K'], 0), ([2], 0), ([1], 0))
        return DBVALU
    if IDERIV < 0 or IDERIV >= K:
        xermsg((['SLATEC'], 0), (['DBVALU'], 0), (['IDERIV DOES NOT SATISFY 0.LE.IDERIV.LT.K'], 0), ([2], 0), ([1], 0))
        return DBVALU
    KMIDER = K - IDERIV
    KM1 = K - 1
    dintrv(_T, ([N + 1], 0), _X, _INBV, (I_, 0), (MFLAG_, 0))
    if X < T_[oT+K]:
        xermsg((['SLATEC'], 0), (['DBVALU'], 0), (['X IS N0T GREATER THAN OR EQUAL TO T(K)'], 0), ([2], 0), ([1], 0))
        return DBVALU
    if MFLAG_[0] != 0:
        if X > T_[oT+I_[0]]:
            xermsg((['SLATEC'], 0), (['DBVALU'], 0), (['X IS NOT LESS THAN OR EQUAL TO T(N+1)'], 0), ([2], 0), ([1], 0))
            return DBVALU
        while True:
            if I_[0] == K:
                xermsg((['SLATEC'], 0), (['DBVALU'], 0), (['A LEFT LIMITING VALUE CANNOT BE OBTAINED AT T(K)'], 0), ([2], 0), ([1], 0))
                return DBVALU
            I_[0] = I_[0] - 1
            if X == T_[oT+I_[0]]:
                continue
            break
    IMK = I_[0] - K
    for J in range(1, K + 1):
        IMKPJ = IMK + J
        WORK_[oWORK+J] = A_[oA+IMKPJ]
    if IDERIV != 0:
        for J in range(1, IDERIV + 1):
            KMJ = K - J
            FKMJ = float(KMJ)
            for JJ in range(1, KMJ + 1):
                IHI = I_[0] + JJ
                IHMKMJ = IHI - KMJ
                WORK_[oWORK+JJ] = (WORK_[oWORK+JJ+1] - WORK_[oWORK+JJ])/(T_[oT+IHI] - T_[oT+IHMKMJ])*FKMJ
    if IDERIV == KM1:
        DBVALU = WORK_[oWORK+1]
        return DBVALU
    IP1 = I_[0] + 1
    KPK = K + K
    J1 = K + 1
    J2 = KPK + 1
    for J in range(1, KMIDER + 1):
        IPJ = I_[0] + J
        WORK_[oWORK+J1] = T_[oT+IPJ] - X
        IP1MJ = IP1 - J
        WORK_[oWORK+J2] = X - T_[oT+IP1MJ]
        J1 = J1 + 1
        J2 = J2 + 1
    IDERP1 = IDERIV + 1
    for J in range(IDERP1, KM1 + 1):
        KMJ = K - J
        ILO = KMJ
        for JJ in range(1, KMJ + 1):
            WORK_[oWORK+JJ] = (WORK_[oWORK+JJ+1]*WORK_[oWORK+KPK + ILO] + WORK_[oWORK+JJ]*WORK_[oWORK+K + JJ])/(WORK_[oWORK+KPK + ILO] + WORK_[oWORK+K + JJ])
            ILO = ILO - 1
    DBVALU = WORK_[oWORK+1]
    return DBVALU
