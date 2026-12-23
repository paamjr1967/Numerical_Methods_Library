from .d1mach import d1mach
from .dbsgq8 import dbsgq8
from .dintrv import dintrv
from .xermsg import xermsg

def dbfqad(_F, _T, _BCOEF, _N, _K, _ID, _X1, _X2, _TOL, _QUAD, _IERR, _WORK):
    """Compute the integral of a product of a function and a derivative of a K-th order B-spline."""
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    ID = _ID[0][_ID[1]]
    X1 = _X1[0][_X1[1]]
    X2 = _X2[0][_X2[1]]
    TOL_, oTOL = _TOL
    QUAD_, oQUAD = _QUAD
    IERR_, oIERR = _IERR
    IFLG_ = [0]
    ILO_ = [0]
    IL1_ = [0]
    IL2_ = [0]
    MFLAG_ = [0]
    ANS_ = [0.0]
    INBV_ = [0]
    LEFT = NPK = NP1 = 0
    A = AA = B = BB = Q = TA = TB = WTOL = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    BCOEF_, oBCOEF_ = _BCOEF
    oBCOEF = oBCOEF_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IERR_[oIERR] = 1
    QUAD_[oQUAD] = 0.0
    if K < 1:
        xermsg((['SLATEC'], 0), (['DBFQAD'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if N < K:
        xermsg((['SLATEC'], 0), (['DBFQAD'], 0), (['N DOES NOT SATISFY N.GE.K'], 0), ([2], 0), ([1], 0))
        return
    if ID < 0 or ID >= K:
        xermsg((['SLATEC'], 0), (['DBFQAD'], 0), (['ID DOES NOT SATISFY 0.LE.ID.LT.K'], 0), ([2], 0), ([1], 0))
        return
    WTOL = d1mach(([4], 0))
    WTOL = max(WTOL, 1e-18)
    if TOL_[oTOL] < WTOL or TOL_[oTOL] > 0.1:
        xermsg((['SLATEC'], 0), (['DBFQAD'], 0), (['TOL IS LESS DTOL OR GREATER THAN 0.1'], 0), ([2], 0), ([1], 0))
        return
    AA = min(X1, X2)
    BB = max(X1, X2)
    if AA < T_[oT+K]:
        xermsg((['SLATEC'], 0), (['DBFQAD'], 0), (['X1 OR X2 OR BOTH DO NOT SATISFY T(K).LE.X.LE.T(N+1)'], 0), ([2], 0), ([1], 0))
        return
    NP1 = N + 1
    if BB > T_[oT+NP1]:
        xermsg((['SLATEC'], 0), (['DBFQAD'], 0), (['X1 OR X2 OR BOTH DO NOT SATISFY T(K).LE.X.LE.T(N+1)'], 0), ([2], 0), ([1], 0))
        return
    if AA == BB:
        return
    NPK = N + K
    ILO_[0] = 1
    dintrv(_T, ([NPK], 0), ([AA], 0), (ILO_, 0), (IL1_, 0), (MFLAG_, 0))
    dintrv(_T, ([NPK], 0), ([BB], 0), (ILO_, 0), (IL2_, 0), (MFLAG_, 0))
    if IL2_[0] >= NP1:
        IL2_[0] = N
    INBV_[0] = 1
    Q = 0.0
    for LEFT in range(IL1_[0], IL2_[0] + 1):
        TA = T_[oT+LEFT]
        TB = T_[oT+LEFT+1]
        if TA != TB:
            A = max(AA, TA)
            B = min(BB, TB)
            dbsgq8(_F, _T, _BCOEF, _N, _K, _ID, ([A], 0), ([B], 0), (INBV_, 0), _TOL, (ANS_, 0), (IFLG_, 0), _WORK)
            if IFLG_[0] > 1:
                IERR_[oIERR] = 2
            Q = Q + ANS_[0]
    if X1 > X2:
        Q = -Q
    QUAD_[oQUAD] = Q
    return
