from .._rt import _io, _pad, _pow, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

LOLIM_ = [0.0]
UPLIM_ = [0.0]
ERRTOL_ = [0.0]
C1_ = [0.0]
C2_ = [0.0]
C3_ = [0.0]
C4_ = [0.0]
FIRST_ = [True]

def drd(_X, _Y, _Z, _IER):
    """Compute the incomplete or complete elliptic integral of the 2nd kind. For X and Y nonnegative, X+Y and Z positive, DRD(X,Y,Z) = Integral from zero to infinity of -1/2     -1/2     -3/2 (3/2)(t+X)    (t+Y)    (t+Z)    dt. If X or Y is zero, the integral is complete."""
    DRD = 0.0
    X = _X[0][_X[1]]
    Y = _Y[0][_Y[1]]
    Z = _Z[0][_Z[1]]
    IER_, oIER = _IER
    XERN3 = XERN4 = XERN5 = XERN6 = '                '
    TUPLIM = EPSLON = EA = EB = EC = ED = EF = LAMDA = MU = POWER4 = SIGMA = S1 = 0.0
    S2 = XN = XNDEV = XNROOT = YN = YNDEV = YNROOT = ZN = ZNDEV = ZNROOT = 0.0
    if FIRST_[0]:
        ERRTOL_[0] = _pow(d1mach(([3], 0))/3.0, 1.0/6.0)
        LOLIM_[0] = 2.0/_pow(d1mach(([2], 0)), 2.0/3.0)
        TUPLIM = _pow(d1mach(([1], 0)), 1.0/3.0)
        TUPLIM = _pow(0.1*ERRTOL_[0], 1.0/3.0)/TUPLIM
        UPLIM_[0] = TUPLIM*TUPLIM
        C1_[0] = 0.21428571428571427
        C2_[0] = 0.16666666666666666
        C3_[0] = 0.4090909090909091
        C4_[0] = 0.11538461538461539
    FIRST_[0] = False
    DRD = 0.0
    if min(X, Y) < 0.0:
        IER_[oIER] = 1
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        xermsg((['SLATEC'], 0), (['DRD'], 0), (['MIN(X,Y).LT.0 WHERE X = ' + XERN3 + ' AND Y = ' + XERN4], 0), ([1], 0), ([1], 0))
        return DRD
    if max(X, Y, Z) > UPLIM_[0]:
        IER_[oIER] = 3
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        XERN6 = _pad(_io.sformat('(1PE15.6)', [UPLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['DRD'], 0), (['MAX(X,Y,Z).GT.UPLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' Z = ' + XERN5 + ' AND UPLIM = ' + XERN6], 0), ([3], 0), ([1], 0))
        return DRD
    if min(X + Y, Z) < LOLIM_[0]:
        IER_[oIER] = 2
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        XERN6 = _pad(_io.sformat('(1PE15.6)', [LOLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['DRD'], 0), (['MIN(X+Y,Z).LT.LOLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' Z = ' + XERN5 + ' AND LOLIM = ' + XERN6], 0), ([2], 0), ([1], 0))
        return DRD
    IER_[oIER] = 0
    XN = X
    YN = Y
    ZN = Z
    SIGMA = 0.0
    POWER4 = 1.0
    while True:
        MU = (XN + YN + 3.0*ZN)*0.2
        XNDEV = (MU - XN)/MU
        YNDEV = (MU - YN)/MU
        ZNDEV = (MU - ZN)/MU
        EPSLON = max(abs(XNDEV), abs(YNDEV), abs(ZNDEV))
        if EPSLON < ERRTOL_[0]:
            EA = XNDEV*YNDEV
            EB = ZNDEV*ZNDEV
            EC = EA - EB
            ED = EA - 6.0*EB
            EF = ED + EC + EC
            S1 = ED*(-C1_[0] + 0.25*C3_[0]*ED - 1.5*C4_[0]*ZNDEV*EF)
            S2 = ZNDEV*(C2_[0]*EF + ZNDEV*(-(C3_[0]*EC) + ZNDEV*C4_[0]*EA))
            DRD = 3.0*SIGMA + POWER4*(1.0 + S1 + S2)/(MU*sqrt(MU))
            return DRD
        XNROOT = sqrt(XN)
        YNROOT = sqrt(YN)
        ZNROOT = sqrt(ZN)
        LAMDA = XNROOT*(YNROOT + ZNROOT) + YNROOT*ZNROOT
        SIGMA = SIGMA + POWER4/(ZNROOT*(ZN + LAMDA))
        POWER4 = POWER4*0.25
        XN = (XN + LAMDA)*0.25
        YN = (YN + LAMDA)*0.25
        ZN = (ZN + LAMDA)*0.25
        continue
    return DRD
