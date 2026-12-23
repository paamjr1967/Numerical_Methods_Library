from .._rt import _io, _pad, _pow, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

LOLIM_ = [0.0]
UPLIM_ = [0.0]
ERRTOL_ = [0.0]
C1_ = [0.0]
C2_ = [0.0]
C3_ = [0.0]
FIRST_ = [True]

def drf(_X, _Y, _Z, _IER):
    """Compute the incomplete or complete elliptic integral of the 1st kind.  For X, Y, and Z non-negative and at most one of them zero, RF(X,Y,Z) = Integral from zero to infinity of -1/2     -1/2     -1/2 (1/2)(t+X)    (t+Y)    (t+Z)    dt. If X, Y or Z is zero, the integral is complete."""
    DRF = 0.0
    X = _X[0][_X[1]]
    Y = _Y[0][_Y[1]]
    Z = _Z[0][_Z[1]]
    IER_, oIER = _IER
    XERN3 = XERN4 = XERN5 = XERN6 = '                '
    EPSLON = E2 = E3 = LAMDA = MU = S = XN = XNDEV = XNROOT = YN = YNDEV = YNROOT = 0.0
    ZN = ZNDEV = ZNROOT = 0.0
    if FIRST_[0]:
        ERRTOL_[0] = _pow(4.0*d1mach(([3], 0)), 1.0/6.0)
        LOLIM_[0] = 5.0*d1mach(([1], 0))
        UPLIM_[0] = d1mach(([2], 0))/5.0
        C1_[0] = 0.041666666666666664
        C2_[0] = 0.06818181818181818
        C3_[0] = 0.07142857142857142
    FIRST_[0] = False
    DRF = 0.0
    if min(X, Y, Z) < 0.0:
        IER_[oIER] = 1
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        xermsg((['SLATEC'], 0), (['DRF'], 0), (['MIN(X,Y,Z).LT.0 WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' AND Z = ' + XERN5], 0), ([1], 0), ([1], 0))
        return DRF
    if max(X, Y, Z) > UPLIM_[0]:
        IER_[oIER] = 3
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        XERN6 = _pad(_io.sformat('(1PE15.6)', [UPLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['DRF'], 0), (['MAX(X,Y,Z).GT.UPLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' Z = ' + XERN5 + ' AND UPLIM = ' + XERN6], 0), ([3], 0), ([1], 0))
        return DRF
    if min(X + Y, X + Z, Y + Z) < LOLIM_[0]:
        IER_[oIER] = 2
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        XERN6 = _pad(_io.sformat('(1PE15.6)', [LOLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['DRF'], 0), (['MIN(X+Y,X+Z,Y+Z).LT.LOLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' Z = ' + XERN5 + ' AND LOLIM = ' + XERN6], 0), ([2], 0), ([1], 0))
        return DRF
    IER_[oIER] = 0
    XN = X
    YN = Y
    ZN = Z
    while True:
        MU = (XN + YN + ZN)/3.0
        XNDEV = 2.0 - (MU + XN)/MU
        YNDEV = 2.0 - (MU + YN)/MU
        ZNDEV = 2.0 - (MU + ZN)/MU
        EPSLON = max(abs(XNDEV), abs(YNDEV), abs(ZNDEV))
        if EPSLON < ERRTOL_[0]:
            E2 = XNDEV*YNDEV - ZNDEV*ZNDEV
            E3 = XNDEV*YNDEV*ZNDEV
            S = 1.0 + (C1_[0]*E2 - 0.1 - C2_[0]*E3)*E2 + C3_[0]*E3
            DRF = S/sqrt(MU)
            return DRF
        XNROOT = sqrt(XN)
        YNROOT = sqrt(YN)
        ZNROOT = sqrt(ZN)
        LAMDA = XNROOT*(YNROOT + ZNROOT) + YNROOT*ZNROOT
        XN = (XN + LAMDA)*0.25
        YN = (YN + LAMDA)*0.25
        ZN = (ZN + LAMDA)*0.25
        continue
    return DRF
