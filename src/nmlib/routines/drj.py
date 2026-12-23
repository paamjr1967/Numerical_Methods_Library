from .._rt import _io, _pad, _pow, sqrt
from .d1mach import d1mach
from .drc import drc
from .xermsg import xermsg

C1_ = [0.0]
C2_ = [0.0]
C3_ = [0.0]
C4_ = [0.0]
LOLIM_ = [0.0]
UPLIM_ = [0.0]
ERRTOL_ = [0.0]
FIRST_ = [True]

def drj(_X, _Y, _Z, _P, _IER):
    """Compute the incomplete or complete (X or Y or Z is zero) elliptic integral of the 3rd kind.  For X, Y, and Z non- negative, at most one of them zero, and P positive, RJ(X,Y,Z,P) = Integral from zero to infinity of -1/2     -1/2     -1/2     -1 (3/2)(t+X)    (t+Y)    (t+Z)    (t+P)  dt."""
    DRJ = 0.0
    X = _X[0][_X[1]]
    Y = _Y[0][_Y[1]]
    Z = _Z[0][_Z[1]]
    P = _P[0][_P[1]]
    IER_, oIER = _IER
    XERN3 = XERN4 = XERN5 = XERN6 = XERN7 = '                '
    ALFA = BETA = EA = EB = EC = E2 = E3 = EPSLON = LAMDA = MU = PN = PNDEV = 0.0
    POWER4 = SIGMA = S1 = S2 = S3 = XN = XNDEV = XNROOT = YN = YNDEV = YNROOT = ZN = 0.0
    ZNDEV = ZNROOT = 0.0
    if FIRST_[0]:
        ERRTOL_[0] = _pow(d1mach(([3], 0))/3.0, 1.0/6.0)
        LOLIM_[0] = _pow(5.0*d1mach(([1], 0)), 1.0/3.0)
        UPLIM_[0] = 0.3*_pow(d1mach(([2], 0))/5.0, 1.0/3.0)
        C1_[0] = 0.21428571428571427
        C2_[0] = 0.3333333333333333
        C3_[0] = 0.13636363636363635
        C4_[0] = 0.11538461538461539
    FIRST_[0] = False
    DRJ = 0.0
    if min(X, Y, Z) < 0.0:
        IER_[oIER] = 1
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        xermsg((['SLATEC'], 0), (['DRJ'], 0), (['MIN(X,Y,Z).LT.0 WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' AND Z = ' + XERN5], 0), ([1], 0), ([1], 0))
        return DRJ
    if max(X, Y, Z, P) > UPLIM_[0]:
        IER_[oIER] = 3
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        XERN6 = _pad(_io.sformat('(1PE15.6)', [P]), 16)
        XERN7 = _pad(_io.sformat('(1PE15.6)', [UPLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['DRJ'], 0), (['MAX(X,Y,Z,P).GT.UPLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' Z = ' + XERN5 + ' P = ' + XERN6 + ' AND UPLIM = ' + XERN7], 0), ([3], 0), ([1], 0))
        return DRJ
    if min(X + Y, X + Z, Y + Z, P) < LOLIM_[0]:
        IER_[oIER] = 2
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [Z]), 16)
        XERN6 = _pad(_io.sformat('(1PE15.6)', [P]), 16)
        XERN7 = _pad(_io.sformat('(1PE15.6)', [LOLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['RJ'], 0), (['MIN(X+Y,X+Z,Y+Z,P).LT.LOLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' Z = ' + XERN5 + ' P = ' + XERN6 + ' AND LOLIM = '], 0), ([2], 0), ([1], 0))
        return DRJ
    IER_[oIER] = 0
    XN = X
    YN = Y
    ZN = Z
    PN = P
    SIGMA = 0.0
    POWER4 = 1.0
    while True:
        MU = (XN + YN + ZN + PN + PN)*0.2
        XNDEV = (MU - XN)/MU
        YNDEV = (MU - YN)/MU
        ZNDEV = (MU - ZN)/MU
        PNDEV = (MU - PN)/MU
        EPSLON = max(abs(XNDEV), abs(YNDEV), abs(ZNDEV), abs(PNDEV))
        if EPSLON < ERRTOL_[0]:
            EA = XNDEV*(YNDEV + ZNDEV) + YNDEV*ZNDEV
            EB = XNDEV*YNDEV*ZNDEV
            EC = PNDEV*PNDEV
            E2 = EA - 3.0*EC
            E3 = EB + 2.0*PNDEV*(EA - EC)
            S1 = 1.0 + E2*(-C1_[0] + 0.75*C3_[0]*E2 - 1.5*C4_[0]*E3)
            S2 = EB*(0.5*C2_[0] + PNDEV*(-C3_[0] - C3_[0] + PNDEV*C4_[0]))
            S3 = PNDEV*EA*(C2_[0] - PNDEV*C3_[0]) - C2_[0]*PNDEV*EC
            DRJ = 3.0*SIGMA + POWER4*(S1 + S2 + S3)/(MU*sqrt(MU))
            return DRJ
        XNROOT = sqrt(XN)
        YNROOT = sqrt(YN)
        ZNROOT = sqrt(ZN)
        LAMDA = XNROOT*(YNROOT + ZNROOT) + YNROOT*ZNROOT
        ALFA = PN*(XNROOT + YNROOT + ZNROOT) + XNROOT*YNROOT*ZNROOT
        ALFA = ALFA*ALFA
        BETA = PN*(PN + LAMDA)*(PN + LAMDA)
        SIGMA = SIGMA + POWER4*drc(([ALFA], 0), ([BETA], 0), _IER)
        POWER4 = POWER4*0.25
        XN = (XN + LAMDA)*0.25
        YN = (YN + LAMDA)*0.25
        ZN = (ZN + LAMDA)*0.25
        PN = (PN + LAMDA)*0.25
        continue
    return DRJ
