from .d1mach import d1mach
from .dintrv import dintrv
from .dppgq8 import dppgq8
from .xermsg import xermsg

def dpfqad(_F, _LDC, _C, _XI, _LXI, _K, _ID, _X1, _X2, _TOL, _QUAD, _IERR):
    """Compute the integral on (X1,X2) of a product of a function F and the ID-th derivative of a B-spline, (PP-representation)."""
    LDC = _LDC[0][_LDC[1]]
    LXI = _LXI[0][_LXI[1]]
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
    INPPV_ = [0]
    MF1_ = [0]
    MF2_ = [0]
    ANS_ = [0.0]
    LEFT = 0
    A = AA = B = BB = Q = TA = TB = WTOL = 0.0
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    XI_, oXI_ = _XI
    oXI = oXI_ - 1
    IERR_[oIERR] = 1
    QUAD_[oQUAD] = 0.0
    if K < 1:
        xermsg((['SLATEC'], 0), (['DPFQAD'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return
    if LDC < K:
        xermsg((['SLATEC'], 0), (['DPFQAD'], 0), (['LDC DOES NOT SATISFY LDC.GE.K'], 0), ([2], 0), ([1], 0))
        return
    if ID < 0 or ID >= K:
        xermsg((['SLATEC'], 0), (['DPFQAD'], 0), (['ID DOES NOT SATISFY 0.LE.ID.LT.K'], 0), ([2], 0), ([1], 0))
        return
    if LXI < 1:
        xermsg((['SLATEC'], 0), (['DPFQAD'], 0), (['LXI DOES NOT SATISFY LXI.GE.1'], 0), ([2], 0), ([1], 0))
        return
    WTOL = d1mach(([4], 0))
    WTOL = max(WTOL, 1e-18)
    if TOL_[oTOL] < WTOL or TOL_[oTOL] > 0.1:
        xermsg((['SLATEC'], 0), (['DPFQAD'], 0), (['TOL IS LESS DTOL OR GREATER THAN 0.1'], 0), ([2], 0), ([1], 0))
        return
    AA = min(X1, X2)
    BB = max(X1, X2)
    if AA == BB:
        return
    ILO_[0] = 1
    dintrv(_XI, _LXI, ([AA], 0), (ILO_, 0), (IL1_, 0), (MF1_, 0))
    dintrv(_XI, _LXI, ([BB], 0), (ILO_, 0), (IL2_, 0), (MF2_, 0))
    Q = 0.0
    INPPV_[0] = 1
    for LEFT in range(IL1_[0], IL2_[0] + 1):
        TA = XI_[oXI+LEFT]
        A = max(AA, TA)
        if LEFT == 1:
            A = AA
        TB = BB
        if LEFT < LXI:
            TB = XI_[oXI+LEFT+1]
        B = min(BB, TB)
        dppgq8(_F, _LDC, _C, _XI, _LXI, _K, _ID, ([A], 0), ([B], 0), (INPPV_, 0), _TOL, (ANS_, 0), (IFLG_, 0))
        if IFLG_[0] > 1:
            IERR_[oIERR] = 2
        Q = Q + ANS_[0]
    if X1 > X2:
        Q = -Q
    QUAD_[oQUAD] = Q
    return
