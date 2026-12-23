from .dbvalu import dbvalu
from .dintrv import dintrv
from .xermsg import xermsg

GPTS = [0.5773502691896257, 0.2386191860831969, 0.6612093864662645, 0.932469514203152, 0.14887433898163122, 
    0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717]
GWTS = [1.0, 0.46791393457269104, 0.3607615730481386, 0.17132449237917036, 0.29552422471475287, 
    0.26926671930999635, 0.21908636251598204, 0.1494513491505806, 0.06667134430868814]

def dbsqad(_T, _BCOEF, _N, _K, _X1, _X2, _BQUAD, _WORK):
    """Compute the integral of a K-th order B-spline using the B-representation."""
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    X1 = _X1[0][_X1[1]]
    X2 = _X2[0][_X2[1]]
    BQUAD_, oBQUAD = _BQUAD
    IL1_ = [0]
    IL2_ = [0]
    ILO_ = [0]
    INBV_ = [0]
    MFLAG_ = [0]
    I = JF = LEFT = M = MF = NPK = NP1 = 0
    A = AA = B = BB = BMA = BPA = C1 = GX = Q = TA = TB = Y1 = 0.0
    Y2 = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    BCOEF_, oBCOEF_ = _BCOEF
    oBCOEF = oBCOEF_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    SUM = [0.0]*5
    _p1 = 0
    while True:
        if _p1 == 0:
            BQUAD_[oBQUAD] = 0.0
            if K < 1 or K > 20:
                xermsg((['SLATEC'], 0), (['DBSQAD'], 0), (['K DOES NOT SATISFY 1.LE.K.LE.20'], 0), ([2], 0), ([1], 0))
                return
            if N < K:
                xermsg((['SLATEC'], 0), (['DBSQAD'], 0), (['N DOES NOT SATISFY N.GE.K'], 0), ([2], 0), ([1], 0))
                return
            AA = min(X1, X2)
            BB = max(X1, X2)
            if AA < T_[oT+K]:
                xermsg((['SLATEC'], 0), (['DBSQAD'], 0), (['X1 OR X2 OR BOTH DO NOT SATISFY T(K).LE.X.LE.T(N+1)'], 0), ([2], 0), ([1], 0))
                return
            NP1 = N + 1
            if BB > T_[oT+NP1]:
                xermsg((['SLATEC'], 0), (['DBSQAD'], 0), (['X1 OR X2 OR BOTH DO NOT SATISFY T(K).LE.X.LE.T(N+1)'], 0), ([2], 0), ([1], 0))
                return
            if AA == BB:
                return
            NPK = N + K
            JF = 0
            MF = 1
            if not K <= 4:
                JF = 1
                MF = 3
                if K <= 12:
                    _p1 = 10
                    continue
                JF = 4
                MF = 5
            _p1 = 10
        if _p1 == 10:
            for I in range(1, MF + 1):
                SUM[I-1] = 0.0
            ILO_[0] = 1
            INBV_[0] = 1
            dintrv(_T, ([NPK], 0), ([AA], 0), (ILO_, 0), (IL1_, 0), (MFLAG_, 0))
            dintrv(_T, ([NPK], 0), ([BB], 0), (ILO_, 0), (IL2_, 0), (MFLAG_, 0))
            if IL2_[0] >= NP1:
                IL2_[0] = N
            for LEFT in range(IL1_[0], IL2_[0] + 1):
                TA = T_[oT+LEFT]
                TB = T_[oT+LEFT+1]
                if TA != TB:
                    A = max(AA, TA)
                    B = min(BB, TB)
                    BMA = 0.5*(B - A)
                    BPA = 0.5*(B + A)
                    for M in range(1, MF + 1):
                        C1 = BMA*GPTS[JF + M-1]
                        GX = -C1 + BPA
                        Y2 = dbvalu(_T, _BCOEF, _N, _K, ([0], 0), ([GX], 0), (INBV_, 0), _WORK)
                        GX = C1 + BPA
                        Y1 = dbvalu(_T, _BCOEF, _N, _K, ([0], 0), ([GX], 0), (INBV_, 0), _WORK)
                        SUM[M-1] = SUM[M-1] + (Y1 + Y2)*BMA
            Q = 0.0
            for M in range(1, MF + 1):
                Q = Q + GWTS[JF + M-1]*SUM[M-1]
            if X1 > X2:
                Q = -Q
            BQUAD_[oBQUAD] = Q
            return
        break
