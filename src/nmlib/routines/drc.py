from .._rt import _io, _pad, _pow, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

C1_ = [0.0]
C2_ = [0.0]
ERRTOL_ = [0.0]
LOLIM_ = [0.0]
UPLIM_ = [0.0]
FIRST_ = [True]

def drc(_X, _Y, _IER):
    """Calculate a double precision approximation to DRC(X,Y) = Integral from zero to infinity of -1/2     -1 (1/2)(t+X)    (t+Y)  dt, where X is nonnegative and Y is positive."""
    DRC = 0.0
    X = _X[0][_X[1]]
    Y = _Y[0][_Y[1]]
    IER_, oIER = _IER
    XERN3 = XERN4 = XERN5 = '                '
    LAMDA = MU = S = SN = XN = YN = 0.0
    if FIRST_[0]:
        ERRTOL_[0] = _pow(d1mach(([3], 0))/16.0, 1.0/6.0)
        LOLIM_[0] = 5.0*d1mach(([1], 0))
        UPLIM_[0] = d1mach(([2], 0))/5.0
        C1_[0] = 0.14285714285714285
        C2_[0] = 0.4090909090909091
    FIRST_[0] = False
    DRC = 0.0
    if X < 0.0 or Y <= 0.0:
        IER_[oIER] = 1
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        xermsg((['SLATEC'], 0), (['DRC'], 0), (['X.LT.0 .OR. Y.LE.0 WHERE X = ' + XERN3 + ' AND Y = ' + XERN4], 0), ([1], 0), ([1], 0))
        return DRC
    if max(X, Y) > UPLIM_[0]:
        IER_[oIER] = 3
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [UPLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['DRC'], 0), (['MAX(X,Y).GT.UPLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' AND UPLIM = ' + XERN5], 0), ([3], 0), ([1], 0))
        return DRC
    if X + Y < LOLIM_[0]:
        IER_[oIER] = 2
        XERN3 = _pad(_io.sformat('(1PE15.6)', [X]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [Y]), 16)
        XERN5 = _pad(_io.sformat('(1PE15.6)', [LOLIM_[0]]), 16)
        xermsg((['SLATEC'], 0), (['DRC'], 0), (['X+Y.LT.LOLIM WHERE X = ' + XERN3 + ' Y = ' + XERN4 + ' AND LOLIM = ' + XERN5], 0), ([2], 0), ([1], 0))
        return DRC
    IER_[oIER] = 0
    XN = X
    YN = Y
    while True:
        MU = (XN + YN + YN)/3.0
        SN = (YN + MU)/MU - 2.0
        if abs(SN) < ERRTOL_[0]:
            S = SN*SN*(0.3 + SN*(C1_[0] + SN*(0.375 + SN*C2_[0])))
            DRC = (1.0 + S)/sqrt(MU)
            return DRC
        LAMDA = 2.0*sqrt(XN)*sqrt(YN) + YN
        XN = (XN + LAMDA)*0.25
        YN = (YN + LAMDA)*0.25
        continue
    return DRC
