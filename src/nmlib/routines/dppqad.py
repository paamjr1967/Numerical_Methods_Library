from .dintrv import dintrv
from .xermsg import xermsg

def dppqad(_LDC, _C, _XI, _LXI, _K, _X1, _X2, _PQUAD):
    """Compute the integral on (X1,X2) of a K-th order B-spline using the piecewise polynomial (PP) representation."""
    LDC = _LDC[0][_LDC[1]]
    LXI = _LXI[0][_LXI[1]]
    K = _K[0][_K[1]]
    X1 = _X1[0][_X1[1]]
    X2 = _X2[0][_X2[1]]
    PQUAD_, oPQUAD = _PQUAD
    ILO_ = [0]
    IL1_ = [0]
    IL2_ = [0]
    MF1_ = [0]
    MF2_ = [0]
    II = IL = IM = LEFT = 0
    A = AA = BB = DX = FLK = Q = S = TA = TB = X = 0.0
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    XI_, oXI_ = _XI
    oXI = oXI_ - 1
    SS = [0.0, 0.0]
    PQUAD_[oPQUAD] = 0.0
    if K < 1:
        xermsg((['SLATEC'], 0), (['DPPQAD'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if LXI < 1:
        xermsg((['SLATEC'], 0), (['DPPQAD'], 0), (['LXI DOES NOT SATISFY LXI.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if LDC < K:
        xermsg((['SLATEC'], 0), (['DPPQAD'], 0), (['LDC DOES NOT SATISFY LDC.GE.K'], 0), ([2], 0), ([1], 0))
        return
    AA = min(X1, X2)
    BB = max(X1, X2)
    if AA == BB:
        return
    ILO_[0] = 1
    dintrv(_XI, _LXI, ([AA], 0), (ILO_, 0), (IL1_, 0), (MF1_, 0))
    dintrv(_XI, _LXI, ([BB], 0), (ILO_, 0), (IL2_, 0), (MF2_, 0))
    Q = 0.0
    for LEFT in range(IL1_[0], IL2_[0] + 1):
        TA = XI_[oXI+LEFT]
        A = max(AA, TA)
        if LEFT == 1:
            A = AA
        TB = BB
        if LEFT < LXI:
            TB = XI_[oXI+LEFT+1]
        X = min(BB, TB)
        for II in range(1, 3):
            SS[II-1] = 0.0
            DX = X - XI_[oXI+LEFT]
            if DX != 0.0:
                S = C_[oC+K+LEFT*s1C]
                FLK = float(K)
                IM = K - 1
                IL = IM
                for I in range(1, IL + 1):
                    S = S*DX/FLK + C_[oC+IM+LEFT*s1C]
                    IM = IM - 1
                    FLK = FLK - 1.0
                SS[II-1] = S*DX
            X = A
        Q = Q + (SS[0] - SS[1])
    if X1 > X2:
        Q = -Q
    PQUAD_[oPQUAD] = Q
    return
